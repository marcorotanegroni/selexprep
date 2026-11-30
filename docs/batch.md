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

## Using selexprep in Snakemake or Nextflow

- `detect` and `extract` work on a whole dataset: give them every round in one
  call. They write `library_report.json`, `selexprep_manifest.json` and
  `trim_reports.json` for the dataset. Never call `extract` once per round into
  the same `--outdir`: each call rewrites the manifest. To parallelise, run
  whole datasets, each with its own `--outdir`.
- `count` works on one round and can run in parallel across rounds; `qc` runs
  once, after every `count`.
- The name of the per-round FASTA depends on `extraction_mode`
  (`extracted.fasta.gz`, `partial_5p_extracted.fasta.gz`, …). For fixed file
  names, set the mode (`extract --extraction-mode MODE`), or use a checkpoint
  that reads `extraction_mode` from `library_report.json`.
- `detect` holds the reads of every round in memory; `--max-reads-per-round`
  cuts its run time, not its memory. `extract` runs cutadapt on one core.
