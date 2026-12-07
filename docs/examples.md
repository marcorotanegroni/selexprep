# Examples (notebooks)

Two notebooks live in
[`examples/`](https://github.com/marcorotanegroni/selexprep/tree/main/examples),
and GitHub renders them directly. How to download and run them is in
[`examples/README.md`](https://github.com/marcorotanegroni/selexprep/blob/main/examples/README.md).

## [`01_offline_toy_pipeline.ipynb`](https://github.com/marcorotanegroni/selexprep/blob/main/examples/01_offline_toy_pipeline.ipynb) — offline toy pipeline

Runs `detect → extract → count → qc` on synthetic data, with no download. The
constants are planted, so it shows that the pipeline runs end to end and
reproducibly, **not** how accurate inference is on real reads.

## [`02_library_report_interpretation.ipynb`](https://github.com/marcorotanegroni/selexprep/blob/main/examples/02_library_report_interpretation.ipynb) — interpreting real `LibraryReport`s

Walks through cached real `detect` outputs (0.4.7) on four public deposits,
from a `HIGH` clean recovery to an `UNABLE_TO_INFER` failure on pre-trimmed
reads. No network needed: the reports are bundled under `examples/data/`.

Neither notebook is a benchmark. Recovery on paper-documented deposits is in
the [Tier 1 scorecard](https://github.com/marcorotanegroni/selexprep/blob/main/benchmarks/README.md#tier-1--primer-recovery-scorecard).
