# API reference

Stages are run through the [CLI](cli.md). From Python, call `selexprep` as a
subprocess, as
[`01_offline_toy_pipeline.ipynb`](examples.md) does. Stable within 0.x: the
output files themselves (their fields and columns) and the curated-metadata
functions in `selexprep.catalog` (see `STABILITY.md`). The loaders below are a
convenience and may change within 0.x; `json.load` and `pandas.read_parquet`
always work on the same files.

## Running a stage from Python

```python
import subprocess

subprocess.run(
    ["selexprep", "detect", "round_00.fastq.gz", "round_01.fastq.gz",
     "--round-map", "rounds.tsv", "--outdir", "out"],
    check=True,
)
```

With `check=True`, a non-zero exit raises `CalledProcessError`. Exit code 0
does not mean the data are usable; see
[Exit codes and output streams](cli.md#exit-codes-and-output-streams).

## Reading `library_report.json` and the manifest

```python
from pathlib import Path

from selexprep.library.report import read_library_report_json
from selexprep.manifest import read_manifest_json

lr = read_library_report_json(Path("out/library_report.json"))
print(lr.status, lr.extraction_mode, lr.primer_5p, lr.primer_3p, lr.n_length_mode)

m = read_manifest_json(Path("out/selexprep_manifest.json"))
print(m.selexprep_version, m.extraction_mode, m.library_report.primer_5p)
```

Both loaders validate the file and return a frozen pydantic model
(`LibraryReport`, `SelexprepManifestV1`); an unknown or missing field raises an
error. The files are plain JSON, so `json.load` works as well. The fields of
`library_report.json` are described in the
[LibraryReport reference](library-report.md). `detect` writes that file and no
later stage changes it.

## `selexprep_manifest.json`

`extract` writes one manifest per output directory (`OUT`, or `OUT/overridden`
after an override without `--rebuild`). It records that extraction only: `count`
and `qc` do not update it. Fields, in file order:

| Field | What it records |
|---|---|
| `manifest_version` | Always `"selexprep_manifest_v1"`. |
| `selexprep_version`, `python_version` | Versions installed when `extract` ran. |
| `cutadapt_version` | Output of `cutadapt --version`, or `"unknown"` if it could not be run. |
| `dnaio_version`, `pyarrow_version` | Versions installed when `extract` ran. |
| `accession` | The accession, when `run` called `extract`; `null` when you ran `extract` yourself. |
| `bioproject_id` | The BioProject from the ENA metadata, when `run` called `extract`; otherwise `null`. |
| `runs` | When `run` called `extract`: every run `fetch` found for the accession, including runs it skipped. Otherwise `[]`. |
| `input_sha256` | SHA-256 of each input FASTQ, R1 and R2, keyed by file name. With `--sample-sheet`, the demultiplexed files, keyed by their path under `demux/` (`round_00/pool1.fastq.gz`); the pooled FASTQ is not hashed. |
| `output_sha256` | SHA-256 of each per-round FASTA, of `trim_reports.json`, and of `strand_report.tsv` and `extract_diff.tsv` when they are written, keyed by path relative to the output directory. `counts.parquet`, `qc/`, `library_report.json` and the manifest itself are not hashed. |
| `library_report` | The `LibraryReport` that `extract` used: `library_report.json` with any override applied. With `--override-primer-*` the primers are yours, the match rates (and, in single-read modes, the random-region lengths) are measured for them on the earliest round, and an `UNABLE_TO_INFER` status becomes `MEDIUM`. |
| `extraction_mode`, `read_source`, `required_action`, `full_insert_recovered` | Copied from `library_report`, for quick filtering. |
| `parameters` | Options as strings. From `extract`: `fastq`, `library_report`, `round_map`, `sample_sheet`, `paired_r2` (paths as typed, lists comma-separated), `override_primer_5p`, `override_primer_3p`, `rebuild` (`"True"`/`"False"`) and `outdir`, with `""` for an option not given, plus `extraction_mode` when given. From `run`: `backend` and `resume`. |
| `runtime_seconds_per_stage` | Always `{}` in 0.4.x: reserved. |
| `flags` | Always `[]` in 0.4.x: reserved. QC flags are in `qc/flags.yaml`. |
| `sampling_seed` | `detect`'s `--sampling-seed`, copied from `library_report`. |

`parameters` holds the paths as you typed them, and `trim_reports.json` holds
the cutadapt commands with their paths, so the manifest's bytes change with the
input and output paths even when every other output is identical.

## `counts.parquet`

`count` writes one `round_NN/counts.parquet` per round, one row per unique
sequence, sorted by `rank`:

| Column | Type | Meaning |
|---|---|---|
| `sequence` | string | The sequence as extracted. From `extracted.fasta.gz`, the random region in forward orientation. From a `partial_*` file, it still holds the constant on the untrimmed side and anything beyond it. With `--from-pretrimmed-fastq`, the reads as given. |
| `reads` | int64 | Copies of the sequence in the input file. |
| `rank` | int64 | 1 = most reads, then 2, 3, … Every row has its own rank: sequences with equal `reads` get consecutive ranks in an order that is not defined (it is the same for the same input and software versions). |
| `rpm` | float64 | Reads per million: `reads` / total reads in the input file × 1,000,000. For `extracted.fasta.gz` the total is the round's extracted reads, not its raw reads; the raw counts are `n_in` / `n_out` in `trim_reports.json`. |

The file has no round column: the round is the `NN` of its `round_NN/` folder.
To load several rounds into one table, add it yourself:

```python
from pathlib import Path

import pandas as pd

frames = []
for f in sorted(Path("out").glob("round_[0-9]*/counts.parquet")):
    df = pd.read_parquet(f)
    df["round"] = int(f.parent.name.removeprefix("round_"))
    frames.append(df)
counts = pd.concat(frames, ignore_index=True)
```

The columns are the same in every extraction mode, so check `extraction_mode`
in the `selexprep_manifest.json` of the same output directory before using the
counts (`library_report.json` does not record an override): only
`BOTH_PRIMERS_SINGLE_READ` counts are random regions. When the input holds no
reads, `count` writes no `counts.parquet`. In R, read the file with
`arrow::read_parquet()`.

## `trim_reports.json`

A list with one object per input FASTQ: `cutadapt_cmd` (the command, input
FASTQ(s) last), `n_in` and `n_out` (reads in and kept), `return_code`, and
`output_paths` (its `round_NN/` folder gives the round). Retention is
`n_out` / `n_in`.
