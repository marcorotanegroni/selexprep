# Batches and workflow managers

`selexprep run` processes many accessions in one pass — emitting per-dataset
outputs plus a corpus-level summary — and is resumable.

For local datasets or a workflow manager, see
[Using selexprep in Snakemake or Nextflow](#using-selexprep-in-snakemake-or-nextflow).

## Input: an accessions TSV

```text
accession
PRJNA615076
PRJEB28411
```

One accession per line, under an `accession` header column.

## Run

```bash
selexprep run accessions.tsv --outdir out --resume
```

For each accession `selexprep` runs the full `fetch → detect → extract → count →
qc` chain (the round map is auto-populated from ENA/SRA metadata) and writes
`out/<accession>/`. `--resume` skips accessions already completed, so a killed
run restarts where it left off.

## Outputs

- `out/<accession>/` — per-dataset `library_report.json`, extracted FASTA(s),
  per-round counts, `selexprep_manifest.json`, and a `qc/` folder.
- `out/run_summary.tsv` — one row per accession
  ([columns and statuses](#run_summarytsv)).

The flags in `qc/flags.yaml` are explained in [QC flags](own-reads.md#qc-flags).

Each dataset carries its own `LibraryReport`, so a `HIGH` dataset and an
`UNABLE_TO_INFER` one can sit side by side in the same batch — the latter is
flagged, never silently miscalled. See the
[LibraryReport reference](library-report.md) for the fields.

`run` exits 0 once `run_summary.tsv` is written, even when some accessions
failed; with `--stop-on-error` it stops at the first failure and exits 1. See
[exit codes](cli.md#exit-codes-and-output-streams).

While it works, `run` prints one progress line per accession and stage on
stderr; the summary goes to stdout at the end.

### `run_summary.tsv`

Columns, in order: `accession`, `status`, `last_stage_completed`,
`library_report_status` (the status `detect` gave), `extraction_mode`,
`required_action`, `confidence`, `flags_raised` (the number of QC flags; their
names are in `out/<accession>/qc/flags.yaml`) and `notes`.

| `status` | Meaning |
|---|---|
| `OK` | every stage ran |
| `SKIPPED_READ_MERGING_RECOMMENDED` | the constants are on different mates: `extract` wrote half-inserts, and `count` and `qc` were skipped (`skipped (merging)` in the console summary; see [Paired-end reads](own-reads.md#paired-end-reads)) |
| `FETCH_REFUSED`, `EXTRACT_REFUSED` | a step by hand is needed (below) |
| `FETCH_FAILED` | downloads failed, or no round could be assigned (as after `--allow-manual-review`); see `notes` |
| `DETECT_FAILED`, `EXTRACT_FAILED`, `COUNT_FAILED`, `QC_FAILED` | that stage stopped with an error; the message is in `notes` |
| `UNEXPECTED_FAILURE` | an error outside any stage; please report it |

`--stop-on-error` stops at any status other than `OK` and
`SKIPPED_READ_MERGING_RECOMMENDED`. Use counts only from `OK` rows whose
`extraction_mode` is `BOTH_PRIMERS_SINGLE_READ`.

## Continuing an accession by hand

`run` takes no primer or round options, so two statuses in `run_summary.tsv`
need a step by hand:

- `FETCH_REFUSED`: the ENA metadata gives no round number. Follow
  [When fetch refuses](cli.md#when-fetch-refuses-no-round-number-in-the-metadata)
  with `out/<ACC>` as the output directory.
- `EXTRACT_REFUSED`: `detect` returned `UNABLE_TO_INFER`. Extract with your
  primers, then count every round and run `qc`:

    ```bash
    selexprep extract out/ACC/round_[0-9]*/*.fastq.gz \
        --library-report out/ACC/library_report.json --round-map out/ACC/rounds.tsv \
        --override-primer-5p SEQ --override-primer-3p SEQ --rebuild --outdir out/ACC
    for f in out/ACC/round_[0-9]*/*extracted.fasta.gz; do d=$(dirname "$f"); selexprep count "$f" --round "${d##*round_}" --outdir out/ACC; done
    selexprep qc out/ACC/selexprep_manifest.json
    ```

    For a paired-end accession, pass only the `_1` files as arguments
    (`out/ACC/round_[0-9]*/*_1.fastq.gz`) and each `_2` file with its own
    `--paired-r2`. Do not finish with `run --resume`: it reads the unchanged
    `library_report.json` and can skip counting the new extraction.

## Using selexprep in Snakemake or Nextflow

- `detect` and `extract` work on a whole dataset: give them every round in one
  call, and each dataset its own `--outdir`. `extract` writes the per-round
  FASTAs, `selexprep_manifest.json`, `trim_reports.json` and, for some
  libraries, `strand_report.tsv` and `reoriented/`.
- In a rule, always pass `--rebuild` to `extract`. Without an override it
  overwrites the earlier outputs in place and writes no `extract_diff.tsv`, so
  a re-run never stops on leftovers. Without it, `extract` exits 2 when a
  per-round FASTA, `selexprep_manifest.json` or `trim_reports.json` is already
  in `--outdir`. Empty `round_NN/` or `qc/` folders made by the workflow
  manager are fine.
- Round `r` is written to `round_{r:02d}/` (`round_00/`, `round_12/`,
  `round_123/`). `count` works on one round and can run in parallel across
  rounds; `qc` runs once, after every `count`. Every stage runs on one core.
- The per-round FASTA name depends on `extraction_mode` (`extracted.fasta.gz`,
  `partial_5p_extracted.fasta.gz`, …). Use a checkpoint that reads
  `extraction_mode` from the `selexprep_manifest.json` that `extract` wrote
  (`library_report.json` does not record an override), and count only
  `BOTH_PRIMERS_SINGLE_READ` outputs. Forcing
  `--extraction-mode MODE --rebuild` gives fixed names only if every dataset
  has that layout: on another layout `extract` keeps few reads and still exits
  0 (it warns; compare `n_out` with `n_in` in `trim_reports.json`).
- Give `--paired-r2` once per R2 file, in the same order as the R1 files.
- `detect` reads every round into memory before it subsamples, so
  `--max-reads-per-round` shortens its run time, not its peak memory.
- `run` rewrites `OUT/run_summary.tsv` on every call with only that call's
  accessions: do not point parallel `run` jobs at one `--outdir`. Give each job
  its own accessions TSV and `--outdir`, and concatenate the summaries.
