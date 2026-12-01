# Examples

A suggested path for a first-time user, in order:

## 1. See it run — offline

[`01_offline_toy_pipeline.ipynb`](01_offline_toy_pipeline.ipynb) runs the full
`detect → extract → count → qc` pipeline on a tiny synthetic library — **no
network, no accession, no HPC** — and ends by reading the counts back into a
table of enrichment across rounds. It's the fastest way to see what each stage
consumes and produces, and the annotated walkthrough of the by-hand path for reads that end at the 3'
constant; for reads that run into the adapter, see
[what to check](../README.md#using-your-own-reads-what-to-check).

Read it on GitHub as is, or run it: it needs only the notebook file and an
environment with selexprep and Jupyter.

```bash
pip install selexprep jupyterlab
curl -LO https://raw.githubusercontent.com/marcorotanegroni/selexprep/v0.4.8/examples/01_offline_toy_pipeline.ipynb
jupyter lab 01_offline_toy_pipeline.ipynb
```

Use the tag that matches `selexprep --version`. The notebook writes its demo
reads and outputs to `demo/` next to itself (in a clone, `examples/demo/`,
which git ignores).

> The demo library is *synthetic* (planted constants), so it proves the pipeline
> runs deterministically end-to-end — not how accurate inference is on messy real
> reads. For that evidence, see the Tier 1 scorecard under [`../benchmarks/`](../benchmarks/).

## 2. Run it for real — one public accession

The normal use is a single command. See the
[project quickstart](../README.md#quick-start); in short:

```bash
printf 'accession\nPRJNA615076\n' > accessions.tsv
selexprep run accessions.tsv --outdir out
```

Outputs land in `out/<accession>/`: `library_report.json`,
`round_NN/counts.parquet`, `qc/flags.yaml`, plus the corpus-level
`out/run_summary.tsv`. [`run_public_accession.sh`](run_public_accession.sh)
runs the same command as a script (`bash examples/run_public_accession.sh`),
writing to `examples/demo_public/out/` with `--resume --stop-on-error` —
it fetches about 300 MB from ENA, so it needs network and takes several
minutes.

## 3. Read the output — interpret a LibraryReport

[`02_library_report_interpretation.ipynb`](02_library_report_interpretation.ipynb)
walks through the `LibraryReport` fields (status, extraction_mode,
required_action, …) on cached real `detect` outputs (0.4.7) for four public
deposits: a `HIGH` clean recovery, a `HIGH` call whose 3′ constant is shorter
than the published one, a `MEDIUM` one-round paired-end deposit with the
constants on different mates, and an `UNABLE_TO_INFER` safe failure on
pre-trimmed reads. No network needed: the reports are under `data/`
(`regenerate_reports.sh` is the maintainer script that rebuilds them). Read
this once and the JSON in your own `out/` folders stops being opaque.
