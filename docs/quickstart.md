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

## Running the stages yourself

`run` exists because per-deposit details vary — notably **paired-end** layout
(R1 passed positionally, R2 via `--paired-r2`) and per-round file naming. To
drive the individual commands (`detect`, `extract`, `count`, `qc`) on a small
local dataset, see [`01_offline_toy_pipeline.ipynb`](examples.md); for every flag, see the
[CLI reference](cli.md), and for the round map, its [format](cli.md#round-map).

## When inference is uncertain

If `detect` returns `status: UNABLE_TO_INFER`, `extract` refuses rather than
guessing — supply `--override-primer-5p` / `--override-primer-3p` to proceed.
See [Limitations](limitations.md) for what `selexprep` does and does not do.
