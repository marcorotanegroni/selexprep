# Quick start

Process a single public SELEX accession from raw reads to QC — without supplying
primers. Prefer a fully offline, hands-on version? See the [examples](examples.md):
`01_offline_toy_pipeline.ipynb` runs every stage on synthetic data with no network.

## Install

selexprep needs Python 3.10 or newer (the system Python on macOS is 3.9).

```bash
python3 -m venv selexprep-env
source selexprep-env/bin/activate    # Windows: selexprep-env\Scripts\activate
python3 -m pip install selexprep     # pulls in cutadapt
selexprep --version
```

Or with Bioconda: `mamba install -c conda-forge -c bioconda selexprep`. A
BioContainers image, `quay.io/biocontainers/selexprep`, is also available. The
README's Install section covers the other routes. Working from a clone?
`uv sync --extra dev` from the repo root.

## Preview, then run

```bash
# Preview metadata only — no download
selexprep inspect PRJNA615076

# One accession, end to end
printf "accession\nPRJNA615076\n" > accessions.tsv
selexprep run accessions.tsv --outdir out
```

PRJNA615076 is 11 paired-end rounds, about 300 MB from ENA, so expect several
minutes. `run` prints a progress line for each stage on stderr, and its summary
when it finishes.

`run` chains `fetch → detect → extract → count → qc` for each accession and
writes everything under `out/<accession>/`:

- `library_report.json` — inferred primers + `status` / `extraction_mode` /
  `required_action` (see the [LibraryReport reference](library-report.md)).
- `round_NN/extracted.fasta.gz` + `counts.parquet` — per round (round numbers are
  whatever the deposit used; PRJNA615076's are 0, 2, 3, …, 11).
- `selexprep_manifest.json` — reproducibility manifest (dependency versions,
  deterministic hashes, captured parameters).
- `qc/` — four diagnostic PNGs + `flags.yaml`.

## Check the result

1. `out/run_summary.tsv`: `status` is `OK` when every stage ran
   ([other values](batch.md#run_summarytsv)).
2. `out/PRJNA615076/library_report.json`: compare `status`, `primer_5p`,
   `primer_3p` and `n_length_mode` with the publication
   ([what to check](own-reads.md#check-what-detect-called)).
3. `out/PRJNA615076/qc/flags.yaml`: the [QC flags](own-reads.md#qc-flags).
4. To rank sequences across rounds, see
   [After counting](https://github.com/marcorotanegroni/selexprep#after-counting).

## Running the stages yourself

`run` works on accessions only. For FASTQ files already on disk, run `detect`,
`extract`, `count` and `qc` yourself: see
[I only have my own local FASTQs](https://github.com/marcorotanegroni/selexprep#i-only-have-my-own-local-fastqs);
[`01_offline_toy_pipeline.ipynb`](https://github.com/marcorotanegroni/selexprep/blob/main/examples/01_offline_toy_pipeline.ipynb)
runs the same commands on synthetic data. Every flag is in the
[CLI reference](cli.md), the round map in its [format](cli.md#round-map).

## When inference is uncertain

If `detect` returns `status: UNABLE_TO_INFER`, `extract` refuses rather than
guessing — supply `--override-primer-5p` / `--override-primer-3p` to proceed
([details](own-reads.md#when-detect-returns-unable_to_infer)). For your own
reads, [Your own reads](own-reads.md) says what to check after `detect`.
See [Limitations](limitations.md) for what `selexprep` does and does not do.
