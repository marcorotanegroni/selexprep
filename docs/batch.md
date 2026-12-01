# Batch processing

`selexprep run` processes many accessions in one pass — emitting per-dataset
outputs plus a corpus-level summary — and is resumable.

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
- `out/run_summary.tsv` — one row per accession: status, last stage completed,
  `LibraryReport` status, extraction mode, required action and QC flags raised.

Each dataset carries its own `LibraryReport`, so a `HIGH` dataset and an
`UNABLE_TO_INFER` one can sit side by side in the same batch — the latter is
flagged, never silently miscalled. See the
[LibraryReport reference](library-report.md) for the fields.

`run` exits 0 once `run_summary.tsv` is written, even when some accessions
failed; with `--stop-on-error` it stops at the first failure and exits 1. See
[exit codes](cli.md#exit-codes-and-output-streams).

While it works, `run` prints one progress line per accession and stage on
stderr; the summary goes to stdout at the end.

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
    selexprep count out/ACC/round_00/extracted.fasta.gz --round 0 --outdir out/ACC   # once per round
    selexprep qc out/ACC/selexprep_manifest.json
    ```

    For a paired-end accession, pass only the `_1` files as arguments
    (`out/ACC/round_[0-9]*/*_1.fastq.gz`) and each `_2` file with its own
    `--paired-r2`. Do not finish with `run --resume`: it reads the unchanged
    `library_report.json` and can skip counting the new extraction.

## Using selexprep in Snakemake or Nextflow

- `detect` and `extract` work on a whole dataset: give them every round in one
  call. `detect` writes `library_report.json`; `extract` writes the per-round
  FASTAs, `selexprep_manifest.json` and `trim_reports.json` (plus
  `strand_report.tsv` for MIXED or REVERSE libraries). Without `--rebuild`,
  `extract` exits 2 when a per-round FASTA, `selexprep_manifest.json` or
  `trim_reports.json` is already in `--outdir`: declare all of them as outputs
  of the rule, so the workflow manager removes them before a re-run, or pass
  `--rebuild`. For the same reason a second `extract` into the same `--outdir`
  is refused: to parallelise, run whole datasets, each with its own
  `--outdir`.
- `count` works on one round and can run in parallel across rounds; `qc` runs
  once, after every `count`.
- The name of the per-round FASTA depends on `extraction_mode`
  (`extracted.fasta.gz`, `partial_5p_extracted.fasta.gz`, …). For fixed file
  names, set the mode with `extract --extraction-mode MODE --rebuild` (without
  `--rebuild`, any `--extraction-mode` or `--override-primer-*` sends every
  output to `OUT/overridden/`), or use a checkpoint that reads
  `extraction_mode` from the `selexprep_manifest.json` that `extract` wrote
  (`library_report.json` does not record an override).
- `detect` holds the reads of every round in memory; `--max-reads-per-round`
  cuts its run time, not its memory. `extract` runs cutadapt on one core.
