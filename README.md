# selexprep

[![Tests](https://github.com/marcorotanegroni/selexprep/actions/workflows/tests.yml/badge.svg)](https://github.com/marcorotanegroni/selexprep/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://github.com/marcorotanegroni/selexprep/blob/main/LICENSE)
[![Python](https://img.shields.io/badge/python-3.10%2B-blue.svg)](https://www.python.org/)

**Accession-first preprocessing for public HT-SELEX, with primer auto-inference
and safe failure modes.**

Give `selexprep` a public accession (or your own FASTQs) and it **infers the
primer/constant regions from the reads**, strips them, and emits clean per-round
random-region FASTAs + count tables — with an explicit confidence level and a
reproducible manifest. When it can't infer the library with confidence, it
**says so and refuses to guess** rather than emitting fabricated primers.

Documentation: [quick start](https://github.com/marcorotanegroni/selexprep/blob/main/docs/quickstart.md) ·
[CLI reference](https://github.com/marcorotanegroni/selexprep/blob/main/docs/cli.md) ·
[your own reads](https://github.com/marcorotanegroni/selexprep/blob/main/docs/own-reads.md) ·
[LibraryReport fields](https://github.com/marcorotanegroni/selexprep/blob/main/docs/library-report.md) ·
[batches and workflow managers](https://github.com/marcorotanegroni/selexprep/blob/main/docs/batch.md) ·
[output files](https://github.com/marcorotanegroni/selexprep/blob/main/docs/api.md) ·
[limitations](https://github.com/marcorotanegroni/selexprep/blob/main/docs/limitations.md)

In the commands, options and output fields (`--override-primer-5p`,
`primer_5p`, ...), *primer* means the library constant flanking the random
region, which usually contains the primer-binding site; the *random region* (N
region; N40 = 40 random bases) is what lies between the two constants.

It's the step *before* the existing SELEX toolchain. Tools like FASTAptameR,
AptaSUITE and RaptGen start from trimmed reads or from known primers.
`selexprep` produces the trimmed reads and the primers these tools need,
starting from a raw public deposit or your own run (see
[Feeding downstream tools](https://github.com/marcorotanegroni/selexprep/blob/main/docs/own-reads.md#feeding-downstream-tools)).

```
  accession ──▶ fetch ──▶ detect ────▶ extract ───▶ count ────▶ qc
                       (infer        (trim per     (unique     (flags +
                        primers)      round)        seqs)       4 plots)
```

For an accession, `run` chains every stage. **Have FASTQ files from your own
run?** Run `detect`, `extract`, `count` and `qc` yourself: see
[I only have my own local FASTQs](https://github.com/marcorotanegroni/selexprep#i-only-have-my-own-local-fastqs).

**What input it expects.** Single- or paired-end short-read FASTQ, gzipped or
not, from an INSDC accession (ENA, NCBI SRA or DDBJ) or your own run. Each read,
or each read pair, should cover 5' constant + random region + 3' constant, with
the constants at a fixed position; reads that run on into the sequencing adapter
can be processed, but `detect` may then take the adapter for the 3' constant (see
[what to check](https://github.com/marcorotanegroni/selexprep#using-your-own-reads-what-to-check)).
The earliest round needs at least 500 reads, or `detect` returns
`UNABLE_TO_INFER`. Single rounds, paired-end and pre-trimmed reads are covered
under [Common situations](https://github.com/marcorotanegroni/selexprep#common-situations); rounds pooled in one FASTQ
with a 5' barcode need
[`extract --sample-sheet`](https://github.com/marcorotanegroni/selexprep/blob/main/docs/cli.md#multiplexed-fastq).

> **Status: beta.** What is stable and what is experimental is listed in
> [`STABILITY.md`](https://github.com/marcorotanegroni/selexprep/blob/main/STABILITY.md).

---

## Install

selexprep needs Python 3.10 or newer (check with `python3 --version`; the
system Python on macOS is 3.9). Install it in a virtual environment:

```bash
python3 -m venv selexprep-env
source selexprep-env/bin/activate     # Windows: selexprep-env\Scripts\activate
python3 -m pip install selexprep      # pulls in cutadapt, the only external tool
selexprep --version
```

In a new terminal, run the `activate` line again before using selexprep. If pip
reports `Requires-Python >=3.10` or `No matching distribution found for selexprep`,
your Python is too old: install 3.10 or newer (python.org, Homebrew, or
`uv python install 3.12`), or run `uv tool install selexprep`, which fetches a
suitable Python.

Other routes:

```bash
# Bioconda (also covers Intel macOS and ARM Linux)
mamba install -c conda-forge -c bioconda selexprep

# BioContainers image (linux/amd64; on Apple silicon add --platform linux/amd64)
docker run --rm -v "$PWD":/data -w /data \
    quay.io/biocontainers/selexprep:0.4.8--pyhdfd78af_0 selexprep --help
apptainer exec docker://quay.io/biocontainers/selexprep:0.4.8--pyhdfd78af_0 selexprep --help
```

Other image tags are listed at
<https://quay.io/repository/biocontainers/selexprep?tab=tags>. cutadapt has
prebuilt wheels for Python 3.10–3.13 on Apple-silicon macOS, x86_64 Linux and
Windows; elsewhere (Python 3.14, Intel macOS, ARM Linux) pip compiles it and
needs a C compiler (`xcode-select --install` on macOS, gcc on Linux), or use
Bioconda. Working from a clone instead? See
[Development](https://github.com/marcorotanegroni/selexprep#development).

**Working in R?** [selexprepR](https://bioconductor.org/packages/selexprepR) on
Bioconductor implements the same method and returns a `SummarizedExperiment`.
The two packages do not read each other's outputs; to load this package's
`counts.parquet` in R, use `arrow::read_parquet()`.

## Quick start

**One accession, no primers supplied.** Write a TSV listing one or more
accessions and point `run` at it. It fetches each dataset, infers the primers
from the reads, then extracts, counts and runs QC:

```bash
selexprep inspect PRJNA615076      # preview only: runs, read counts, file sizes; no download
printf 'accession\nPRJNA615076\n' > accessions.tsv
selexprep run accessions.tsv --outdir out
```

PRJNA615076 is 11 paired-end rounds, about 300 MB from ENA, so expect several
minutes; `run` prints its summary when it finishes. Everything for each
accession lands under `out/<accession>/`:

| Output | What it is |
|---|---|
| `library_report.json` | inferred primers + `status` (`HIGH` / `MEDIUM` / `LOW` / `UNABLE_TO_INFER`) |
| `round_NN/extracted.fasta.gz` | primer-stripped random region, one folder per round |
| `round_NN/counts.parquet` | unique sequences per round, with reads, rank and RPM |
| `qc/flags.yaml` + 4 PNGs | depth-aware QC flags + diagnostic plots |
| `selexprep_manifest.json` | reproducibility manifest from `extract`: hashes, versions, parameters |

`out/run_summary.tsv` has one row per accession; its `status` is `OK` when every
stage ran ([other values](https://github.com/marcorotanegroni/selexprep/blob/main/docs/batch.md#run_summarytsv)). If a batch is
interrupted, re-run the **same** command with `--resume` and finished datasets
are skipped.

> **Watch it run offline in under a minute:**
> [`examples/01_offline_toy_pipeline.ipynb`](https://github.com/marcorotanegroni/selexprep/blob/main/examples/01_offline_toy_pipeline.ipynb)
> runs `detect → extract → count → qc` on a tiny synthetic library.

## Common situations

Find yours; the details are in
[Your own reads](https://github.com/marcorotanegroni/selexprep/blob/main/docs/own-reads.md)
and the [CLI reference](https://github.com/marcorotanegroni/selexprep/blob/main/docs/cli.md).

### "I don't have an accession yet"

Browse the bundled catalog of public SELEX deposits, then preview a hit
before giving it to `run`:

```bash
selexprep catalog list --target IL-10RA --insdc-only
selexprep catalog show PRJNA315881
selexprep inspect PRJNA315881                         # runs and file sizes, no download
selexprep fetch PRJNA315881 --outdir tmp --dry-run    # which runs get a round number
```

Check the size first: some deposits are tens of GB (PRJNA315881 is about
28 GB), and runs that pool several rounds cannot be given a round number, so
`run` skips them. PRJNA315881 keeps only round 5, so `run` would infer from one
late round: check the dry-run plan before running
([how](https://github.com/marcorotanegroni/selexprep/blob/main/docs/cli.md#fetch--download-fastq--round-map)).
Only INSDC rows can be fetched (`--insdc-only`); figshare and Zenodo rows are
pointers. `--target` and `--min-rounds` search columns filled for only a few
rows, so a miss does not mean there is no data
([search the curated fields instead](https://github.com/marcorotanegroni/selexprep/blob/main/docs/api.md#curated-catalog-metadata)).
Do not use `run` on PRJNA321551 (CCR7), which mixes simulated runs into its
rounds: see [Known problem deposits](https://github.com/marcorotanegroni/selexprep/blob/main/docs/limitations.md#known-problem-deposits).

### "fetch refused: no round number in the metadata"

`fetch` and `run` take each run's round number from the ENA metadata, and
refuse to download when no run has one (`FETCH_REFUSED`). If you can tell the
rounds apart yourself, for example from the paper, download the runs with
`--allow-manual-review` and give them a round map: see
[When fetch refuses](https://github.com/marcorotanegroni/selexprep/blob/main/docs/cli.md#when-fetch-refuses-no-round-number-in-the-metadata).

### "I only have my own local FASTQs"

`run` is for accessions; for files already on disk, drive the stages yourself.
This is also how you inspect an intermediate or re-extract with corrected
primers:

```bash
# detect needs a round map: it infers the boundary on the earliest round and checks it on the others
printf 'file\tround_number\nround_00.fastq.gz\t0\nround_01.fastq.gz\t1\nround_02.fastq.gz\t2\n' > rounds.tsv

selexprep detect round_00.fastq.gz round_01.fastq.gz round_02.fastq.gz \
    --round-map rounds.tsv --outdir ./out

# Stop and read what detect printed: status, primer_5p, primer_3p and the random-region
# length should match your design. If they do not, or detect warned about an adapter,
# give extract your own primers (see "Using your own reads: what to check" below).

selexprep extract round_00.fastq.gz round_01.fastq.gz round_02.fastq.gz \
    --library-report ./out/library_report.json --round-map rounds.tsv --outdir ./out

for f in ./out/round_[0-9]*/*extracted.fasta.gz; do
    [ -e "$f" ] || continue
    d=$(dirname "$f"); selexprep count "$f" --round "${d##*round_}" --outdir ./out
done

selexprep qc ./out/selexprep_manifest.json
```

The round map is a tab-separated file with the header `file<TAB>round_number`
and one line per FASTQ, gzipped or not; files are matched by file name only, so
input file names must be unique
([details](https://github.com/marcorotanegroni/selexprep/blob/main/docs/cli.md#round-map)).
Files that share a `round_number` are pooled into one `round_NN/`; to keep
replicates apart, run `extract` and `count` once per replicate, each with its
own round map and `--outdir`, reusing the same `library_report.json`. The `for`
loop counts the full-insert or one-sided FASTA of every round; it skips the
`_R1`/`_R2` half-inserts of a split-primer extraction, which must not be counted.

### Using your own reads: what to check

Right after `detect`, before `extract`, check what it called. It prints the
`status`, the `extraction_mode`, the called `primer_5p` and `primer_3p`, the
most common random-region length (printed as `random region`, `n_length_mode`
in `out/library_report.json`) and the orientation.
They should match your library design; `primer_3p` is your reverse primer as
ordered, reverse-complemented.

| `status` | What to do |
|---|---|
| `HIGH` | still not a verified boundary: check the primers and length against your design |
| `MEDIUM` | weaker support, or only one round: compare with your design |
| `LOW` | `extract` still runs, so give your own primers rather than rely on the call |
| `UNABLE_TO_INFER` | `extract` refuses until you give the primers |

**Reads longer than the construct** run into the sequencing adapter, and
`detect` can call the adapter as the 3' primer or find one constant only. It
usually warns, but a random-region length longer than your design, or a
`primer_3p` that is not your 3' constant, is enough reason to give your own
primers, written as they read in the FASTQ from left to right:

```bash
# your 5' constant as is; your 3' constant as it reads in the FASTQ
# (the reverse primer as ordered, reverse-complemented)
selexprep extract round_*.fastq.gz \
    --library-report ./out/library_report.json --round-map rounds.tsv \
    --override-primer-5p ATCCAGAGTGACGCAGCATTGC \
    --override-primer-3p TGGACACGGTGGCTTAGTCAA \
    --extraction-mode BOTH_PRIMERS_SINGLE_READ \
    --rebuild --outdir ./out
```

With `--rebuild` the outputs go to `./out`, so the `count` loop and `qc` above
work as written. `--rebuild` only overwrites files with the same names: if you
already ran `extract` in `./out`, delete any `round_NN/partial_*extracted*.fasta.gz`
it left before the `count` loop, then run the loop and `qc` again (to keep the
first extraction instead, see
[Reads longer than the construct](https://github.com/marcorotanegroni/selexprep/blob/main/docs/own-reads.md#reads-longer-than-the-construct)).
Reads in both orientations, the QC flags and the status thresholds are in
[Your own reads](https://github.com/marcorotanegroni/selexprep/blob/main/docs/own-reads.md).

### After counting

Each `round_NN/counts.parquet` has one row per unique sequence: `sequence`,
`reads`, `rank` (1 = most reads) and `rpm` (reads per million extracted reads
in that round); the round is the `NN` of its folder. Only
`BOTH_PRIMERS_SINGLE_READ` counts are random regions: check `extraction_mode` in
the `selexprep_manifest.json` of the same output directory first.

To rank sequences by enrichment across rounds, save this as `top_enriched.py` in
the folder that holds `out/` and run `python top_enriched.py` with selexprep's
environment active (any Python with pandas and pyarrow works). It compares the
last round with the first, with a pseudocount of half a read, and writes the top
20 rows to `top_enriched.csv`, which opens in Excel (change `.head(20)` to keep
more):

```python
from pathlib import Path

import numpy as np
import pandas as pd

outdir = Path("out")  # the folder you ran count into: out/<ACCESSION> after run, out/overridden after an override without --rebuild
files = sorted(outdir.glob("round_[0-9]*/counts.parquet"))
if not files:
    raise SystemExit(f"no round_NN/counts.parquet under {outdir}: set outdir to the folder you ran count into")
reads = pd.DataFrame(
    {f"reads_round{int(f.parent.name[6:])}": pd.read_parquet(f).set_index("sequence")["reads"] for f in files}
).fillna(0).astype(int)
total = reads.sum()
first, last = reads.columns[0], reads.columns[-1]
reads["log2_enrichment"] = np.log2(
    ((reads[last] + 0.5) / total[last]) / ((reads[first] + 0.5) / total[first])
)
reads.sort_values("log2_enrichment", ascending=False).head(20).to_csv("top_enriched.csv")
```

Sequencing errors create near-copies of abundant sequences, so rows that differ
by one or two bases from a higher-ranked row are usually the same aptamer:
cluster them (for example with FASTAptameR) before calling families. To hand the counts to FASTAptameR, MEME,
RaptGen or AptaSUITE, see
[Feeding downstream tools](https://github.com/marcorotanegroni/selexprep/blob/main/docs/own-reads.md#feeding-downstream-tools).

### "My reads are paired-end (R1 + R2)"

From an accession, `run` detects the paired layout and threads R2 through with
no extra flags. By hand on local files, list **both** R1 and R2 files in the
round map, pass the R1 files as arguments and each R2 file with its own
`--paired-r2`, one R2 per R1, in the same order as the R1 files:

```bash
printf 'file\tround_number\nr0_R1.fastq.gz\t0\nr0_R2.fastq.gz\t0\nr1_R1.fastq.gz\t1\nr1_R2.fastq.gz\t1\n' > rounds.tsv

selexprep detect r0_R1.fastq.gz r1_R1.fastq.gz \
    --paired-r2 r0_R2.fastq.gz --paired-r2 r1_R2.fastq.gz \
    --round-map rounds.tsv --outdir ./out

selexprep extract r0_R1.fastq.gz r1_R1.fastq.gz \
    --paired-r2 r0_R2.fastq.gz --paired-r2 r1_R2.fastq.gz \
    --library-report ./out/library_report.json --round-map rounds.tsv --outdir ./out
```

If the 5' constant is on R1 and the 3' on R2
(`extraction_mode: PAIRED_END_SPLIT_PRIMERS`), `extract` writes two half-inserts
that must not be counted. Merge overlapping pairs first (for example with
vsearch) and run selexprep on the merged reads as single-end
([Paired-end reads](https://github.com/marcorotanegroni/selexprep/blob/main/docs/own-reads.md#paired-end-reads)).

### "I only have the final enriched pool (a single round)"

Pass a one-row round map:

```bash
printf 'file\tround_number\nfinal_pool.fastq.gz\t0\n' > rounds.tsv
selexprep detect final_pool.fastq.gz --round-map rounds.tsv --outdir ./out
```

Without a second round to compare, **the status is capped at `MEDIUM`**: check
the called primers against your design, or give your own with
`--override-primer-5p/3p`
([details](https://github.com/marcorotanegroni/selexprep/blob/main/docs/own-reads.md#a-single-round)).

### "detect returned UNABLE_TO_INFER"

By design, `extract` then **refuses rather than guessing**. If every read is
about as long as your random region, the reads are already trimmed: skip
`extract` and run `count FILE --from-pretrimmed-fastq --round N` for each round.
Otherwise give your constants (from your design or the paper;
`selexprep catalog show ACC` prints `paper_doi` when known) with the `extract`
command under
[Using your own reads: what to check](https://github.com/marcorotanegroni/selexprep#using-your-own-reads-what-to-check),
then run `count` and `qc`. `run` has no primer options: for an accession it
left at `EXTRACT_REFUSED`, see
[Continuing an accession by hand](https://github.com/marcorotanegroni/selexprep/blob/main/docs/batch.md#continuing-an-accession-by-hand).

## CLI reference

Every command supports `--help`. The full reference is in
[`docs/cli.md`](https://github.com/marcorotanegroni/selexprep/blob/main/docs/cli.md), with
[exit codes and output streams](https://github.com/marcorotanegroni/selexprep/blob/main/docs/cli.md#exit-codes-and-output-streams)
for scripts and workflow managers.

| Command | What it does |
|---|---|
| `selexprep inspect <ACC>` | Preview runs, read counts and file sizes from ENA; no download. |
| `selexprep fetch <ACC> --outdir OUT` | Download the FASTQs and write `rounds.tsv`. |
| `selexprep detect <fastq...> --round-map rounds.tsv --outdir OUT` | Infer primers and library structure → `library_report.json`. |
| `selexprep extract <fastq...> --library-report LR.json --round-map rounds.tsv --outdir OUT` | Trim the constants; per-round FASTA + manifest. |
| `selexprep count <extracted.fasta.gz> --round 0 --outdir OUT` | FASTA → `counts.parquet`. |
| `selexprep qc <manifest> [--outdir DIR]` | QC flags + 4 plots in `qc/`. |
| `selexprep run <accessions.tsv> --outdir OUT [--resume]` | All stages for many accessions; writes `run_summary.tsv`. |
| `selexprep catalog list \| show \| version \| refresh` | Browse the bundled catalog of 240 deposits. |

## Output files

After `run`, `out/<ACCESSION>/` also holds what `fetch` wrote: `rounds.tsv`
(which run became which round), `fetch_metadata.json`, and the downloaded FASTQs
inside each `round_NN/`; delete those yourself when done. The full layout,
including the FASTA name of each extraction mode, the `counts.parquet` columns
and the manifest fields, is in the
[output files reference](https://github.com/marcorotanegroni/selexprep/blob/main/docs/api.md#output-layout).

---

## Why it exists (the gap)

No maintained, pip-installable Python tool takes a public HT-SELEX accession or
local FASTQ and produces trimmed per-round FASTAs + count tables + a provenance
manifest **without requiring the user to supply primers**.

| Tool | Accession fetch? | Primer auto-inference? | Safe failure mode? |
|---|---|---|---|
| AptaSUITE (CLI + GUI) | ✗ | ✗ — user supplies | ✗ |
| FASTAptameR | ✗ — consumes already-trimmed | ✗ | ✗ |
| EasyDIVER+ (2025) | ✗ | ✗ — paired-end with known primers | ✗ |
| ht-selex-demo | ✗ | ✗ — Illumina adapters only | ✗ |
| nf-core | ✗ (no SELEX pipelines exist) | — | — |
| **`selexprep`** | ✓ — INSDC | ✓ — positional conservation in the earliest round, checked across rounds; adapters excluded | ✓ — `status` from `HIGH` to `UNABLE_TO_INFER` |

The core inference idea: **the constants are conserved at a fixed position in
every read, while the random region is still diverse in the earliest round.**
`detect` places the boundary where positional conservation falls in the earliest
round provided and scores the call by the match rate and position consistency at
each flank, its persistence across rounds, the consistency of the random-region
length and any adapter matches. `status` rates how well the reads support the inferred primers,
not a verified boundary: sequence conserved inside the random region itself can
be taken for constant (see
[Known limits](https://github.com/marcorotanegroni/selexprep/blob/main/docs/library-report.md#known-limits)).

## Benchmarks

On 7 deposits whose library is documented in a paper, `detect` reproduced both
published constants exactly on 4 and partially on 3 in the pre-specified run
(v0.4.1; 5 and 2 after an in-sample fix), got the random-region length right on
all 6 measurable deposits, and made no primer call on 14 negative controls. The
primer-recovery scorecard, the corpus audit and the catalog completeness audit
are described in
[`benchmarks/README.md`](https://github.com/marcorotanegroni/selexprep/blob/main/benchmarks/README.md);
the semi-synthetic benchmark, with known boundaries, in
[`benchmarks/synthetic/DESIGN.md`](https://github.com/marcorotanegroni/selexprep/blob/main/benchmarks/synthetic/DESIGN.md).

## The catalog

`catalog` lists 240 public SELEX entries: 127 INSDC deposits that `fetch` can
download and 113 figshare/Zenodo pointers, with documented exclusions in
`bioprojects_excluded.csv`. `benchmarks/catalog_completeness_audit.py` re-checks
completeness against live ENA; at the v0.2.1 snapshot (2026-07-03) every ENA
study typed SELEX was included or listed as excluded.

Each deposit also has curated `study_type`, `target`, `target_class`,
`chemistry`, `n_random`, `n_rounds`, `selection_format` and `counter_selection`,
read with `selexprep.catalog.load_metadata()` (or `load_metadata_records()`).
The values come from two independent LLM extractions (Claude and Codex/GPT),
reconciled, and every value cites its source. Where the two extractions agreed,
that is recorded as concordance, not as verification
([details](https://github.com/marcorotanegroni/selexprep/blob/main/docs/api.md#curated-catalog-metadata)).

## What selexprep does *not* do

By design — these are handled by mature tools that consume `selexprep`'s outputs:

| Step | Use |
|---|---|
| Clustering | FASTAptameR |
| Motif discovery | MEME · RaptGen-UI |
| Sequence–structure motif scoring, aptamer ranking | APTANI2: takes one round's raw FASTQ and the constants from `detect` ([details](https://github.com/marcorotanegroni/selexprep/blob/main/docs/limitations.md)) |
| Binding-affinity prediction | RaptGen · DeepSELEX · AptaTrans |
| 3D structure | ViennaRNA · RNAfold |
| Aptamer design | MAWS · RNAtranslator |
| Read merging (paired-end full-insert recovery) | bbmerge · vsearch · pear: merge first, then run selexprep as single-end |

Planned features, such as figshare/Zenodo downloads, are in the
[roadmap](https://github.com/marcorotanegroni/selexprep/blob/main/docs/roadmap.md).

## Determinism + reproducibility

FASTA, TSV and JSON outputs are byte-deterministic for the same inputs, paths and
`--sampling-seed`, and the manifest's `output_sha256` hashes the extraction
outputs; `counts.parquet` and the plots are not hashed
([output files](https://github.com/marcorotanegroni/selexprep/blob/main/docs/api.md), [limitations](https://github.com/marcorotanegroni/selexprep/blob/main/docs/limitations.md)).

## Development

```bash
git clone https://github.com/marcorotanegroni/selexprep && cd selexprep
uv sync --extra dev                  # or: python3 -m pip install -e ".[dev]" and drop `uv run`
uv run pytest -m "not network"       # under a minute; drop -m to include the network tests
uv run ruff check src/ tests/
uv run ruff format --check src/ tests/
uv run mypy src/
```

CI runs the tests, lint and type checks on Python 3.10–3.13 and executes both
example notebooks.

## Getting help

Questions and bug reports: [GitHub issues](https://github.com/marcorotanegroni/selexprep/issues).
For a bug, include `selexprep --version`, the command, its stderr and, when
detection is involved, `library_report.json` or the accession. Pull requests are
welcome; the Development commands above set up a working copy.

## Citation

If you use selexprep, cite the release you ran.
[doi:10.5281/zenodo.21240947](https://doi.org/10.5281/zenodo.21240947) resolves to
the latest version, and its Zenodo record lists the DOI of every release
(`selexprep --version` prints yours). Citation metadata is in
[`CITATION.cff`](https://github.com/marcorotanegroni/selexprep/blob/main/CITATION.cff).

When you reanalyse a public deposit, also cite the original study: its
accession (after `run`, recorded as `accession`, `bioproject_id` and `runs`
in `selexprep_manifest.json`) and the associated publication.
`selexprep catalog show <ACC>` prints `paper_doi` when the catalog has it,
which is rare for INSDC deposits; otherwise look on the ENA or NCBI BioProject
page.

## License

MIT. See [`LICENSE`](https://github.com/marcorotanegroni/selexprep/blob/main/LICENSE). Full development log in [`CHANGELOG.md`](https://github.com/marcorotanegroni/selexprep/blob/main/CHANGELOG.md).
