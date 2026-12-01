# API reference

There is no stable Python API for running the stages (the runner functions
are internal and may change): call the [CLI](cli.md) with `subprocess`, as [`01_offline_toy_pipeline.ipynb`](examples.md) does. The output
files (their fields and columns) and the curated-metadata functions are stable
within 0.x, while the loaders below may change, so `json.load` and `pandas.read_parquet` are always safe (see
[STABILITY.md](https://github.com/marcorotanegroni/selexprep/blob/main/STABILITY.md)).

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

## Output layout

After a complete single-dataset run:

```
out/
├── library_report.json            # primer inference + extraction_mode
├── selexprep_manifest.json        # reproducibility anchor
├── trim_reports.json              # one entry per input FASTQ: cutadapt command, n_in/n_out
├── strand_report.tsv              # only if orientation ∈ {MIXED, REVERSE}
├── extract_diff.tsv               # only with --rebuild + --override-primer-* or --extraction-mode,
│                                  #   over an earlier extraction
├── reoriented/                    # only if orientation = REVERSE: reverse-complemented copies of the inputs
├── demux/                         # only with --sample-sheet
├── overridden/                    # only with --override-primer-* / --extraction-mode
│                                  #   without --rebuild: same layout; count and qc there
├── round_00/
│   ├── extracted.fasta.gz         # full-insert recovery (BOTH_PRIMERS_SINGLE_READ)
│   │   # or partial_5p_extracted.fasta.gz (FIVE_PRIME_ONLY)
│   │   # or partial_3p_extracted.fasta.gz (THREE_PRIME_ONLY)
│   │   # or partial_5p_extracted_R1.fasta.gz + partial_3p_extracted_R2.fasta.gz (PAIRED_END_SPLIT_PRIMERS)
│   └── counts.parquet             # unique sequences
├── round_NN/...
└── qc/
    ├── flags.yaml                 # depth-aware suspicion flags
    ├── read_retention.png         # input vs extracted per round
    ├── primer_match_per_round.png
    ├── n_length_distribution.png  # per-round N-region histograms (faceted)
    └── per_round_panel.png        # unique seqs + Shannon entropy + top-100 coverage
```

After `run`, `out/<ACCESSION>/` also holds what `fetch` wrote: `rounds.tsv`,
`fetch_metadata.json`, and the downloaded FASTQs, which stay in each
`round_NN/`; delete them yourself when done.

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
error. The fields of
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
| `runtime_seconds_per_stage`, `flags` | Reserved: always `{}` and `[]` in 0.4.x. QC flags are in `qc/flags.yaml`. |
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


## `strand_report.tsv`

Written by `extract` when `orientation` is `MIXED` or `REVERSE`. One row per
round, counted on up to the first 10,000 reads of each input FASTQ, before any
reverse-complementing:

| Column | Meaning |
|---|---|
| `round` | Round number. |
| `forward` | Reads starting with `primer_5p` (at most 1 mismatch). |
| `reverse` | Reads starting with the reverse complement of `primer_3p` (at most 1 mismatch). |
| `ambiguous` | Reads matching neither. |

## `extract_diff.tsv`

Written by `extract` with an override and `--rebuild` over an earlier
extraction in the same directory. One row per round:

| Column | Meaning |
|---|---|
| `round` | Round number. |
| `primer_5p_baseline`, `primer_5p_new` | 5' primer of the earlier and the new extraction (empty if none). |
| `primer_3p_baseline`, `primer_3p_new` | 3' primer of the earlier and the new extraction. |
| `n_in` | Reads in, for the new extraction. |
| `n_out_baseline`, `n_out_new` | Reads kept by the earlier and the new extraction (0 for a round only one of them has). |
| `delta_n_out` | `n_out_new` − `n_out_baseline`. |

## Curated catalog metadata

Every catalog deposit has curated values for eight fields: `study_type`,
`target`, `target_class`, `chemistry`, `n_random`, `n_rounds`,
`selection_format` and `counter_selection` (1,491 of the 1,920 cells are
filled). Two independent LLM extractions (Claude and Codex/GPT) read each
deposit's sources and were reconciled; every filled value cites its source.
`load_metadata()` returns the flat table:

```python
from selexprep.catalog import load_metadata

m = load_metadata()
hits = m[m["target"].str.contains("FGF", case=False)]
print(hits[["bioproject_id", "target", "chemistry", "n_rounds"]])
```

Check substring hits by hand: `"IgE"` also matches "Aspergillus *niger*".
`n_rounds` and `n_random` are free text ("six rounds").

Each field has a `<field>_curation` column: `concordant` (both extractions
agree), `single_source:claude` or `single_source:codex` (only one found it),
`adjudicated` (a disagreement resolved against the sources), `verified` (a
single-source value checked against the benchmark) or `not_stated`.
`study_type` is `aptamer_selection`, `tf_ht_selex`, `method_or_other` or
`not_selex`; aptamer selections that `fetch` can download are
`m[(m.study_type == "aptamer_selection") & ~m.bioproject_id.str.contains(":")]`.
`load_metadata_records()` returns the same data with each value's evidence
quote, source and location, and both readings where the extractions disagreed.

The data ship as `catalog/data/curated_metadata.json` (with provenance) and
`curated_metadata.csv` (flat) inside the package. The extraction contract, both
raw extractions and the reconciliation are under
[`benchmarks/dual_extraction/`](https://github.com/marcorotanegroni/selexprep/tree/main/benchmarks/dual_extraction)
in the source repository.
