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
[LibraryReport fields](https://github.com/marcorotanegroni/selexprep/blob/main/docs/library-report.md) ·
[batches and workflow managers](https://github.com/marcorotanegroni/selexprep/blob/main/docs/batch.md) ·
[limitations](https://github.com/marcorotanegroni/selexprep/blob/main/docs/limitations.md)

In the commands, options and output fields (`--override-primer-5p`,
`primer_5p`, ...), *primer* means the library constant flanking the random
region, which usually contains the primer-binding site.

It's the step *before* the existing SELEX toolchain. Tools like FASTAptameR,
AptaSUITE, RaptGen, and AptaTrans assume you already have trimmed reads and
already know your primers. `selexprep` produces exactly those inputs, starting
from a raw public deposit.

```
  accession ──▶ fetch ──▶ detect ────▶ extract ───▶ count ────▶ qc
 (or local             (infer        (trim per     (unique     (flags +
  FASTQs)               primers)      round)        seqs)       4 plots)
```

`run` chains the whole thing for you; the individual verbs (`fetch`, `detect`,
`extract`, `count`, `qc`) are there for when you need to drive one stage by hand.

> **Status — beta.** The core accession/local-FASTQ preprocessing pipeline is
> feature-complete and CI-tested (Python 3.10 / 3.11 / 3.12). The CLI commands and
> the primary output schemas (`library_report.json`, `selexprep_manifest.json`,
> `counts.parquet`) are treated as **stable within the 0.x series**; experimental
> features are listed separately. See [`STABILITY.md`](STABILITY.md) for the full
> stable-vs-experimental surface.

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
reports `No matching distribution found for selexprep (from versions: none)`,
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
Bioconda. Working from a clone instead? See [Development](#development).

**Working in R?** [selexprepR](https://bioconductor.org/packages/selexprepR) on
Bioconductor implements the same method and returns a `SummarizedExperiment`.
The two packages do not read each other's outputs; to load this package's
`counts.parquet` in R, use `arrow::read_parquet()`.

## Quick start

**One accession, no primers supplied.** The whole pipeline is **one command**.
Write a TSV listing one or more accessions, then point `run` at it. It fetches
each dataset, infers the primers from the read content, then extracts, counts,
and QCs — with nothing about the library supplied by you:

```bash
selexprep inspect PRJNA615076      # preview only: runs, read counts, file sizes; no download
printf 'accession\nPRJNA615076\n' > accessions.tsv
selexprep run accessions.tsv --outdir out
```

PRJNA615076 is 11 paired-end rounds, about 300 MB from ENA, so expect several
minutes; `run` prints its summary when it finishes. That's the happy path.
Everything for each accession lands under `out/<accession>/`:

| Output | What it is |
|---|---|
| `library_report.json` | inferred primers + `status` (`HIGH` / `MEDIUM` / `LOW` / `UNABLE_TO_INFER`) |
| `round_NN/extracted.fasta.gz` | primer-stripped random region, one folder per round |
| `round_NN/counts.parquet` | unique sequences per round (reads, rank, RPM) |
| `qc/flags.yaml` + 4 PNGs | depth-aware QC flags + diagnostic plots |
| `selexprep_manifest.json` | reproducibility manifest written by `extract` (input and output hashes, dependency versions, extract parameters) |

A corpus-level `out/run_summary.tsv` spans every accession. If a batch is
interrupted, re-run the **same** command with `--resume` and finished datasets
are skipped.

> **Watch it run, offline, in under a minute.**
> [`examples/01_offline_toy_pipeline.ipynb`](https://github.com/marcorotanegroni/selexprep/blob/main/examples/01_offline_toy_pipeline.ipynb)
> executes the full `detect → extract → count → qc` path on a tiny synthetic
> library — no network, no accession, no HPC. It's the fastest way to *see* what
> each stage produces before pointing the tool at real data.

## Common situations

The situations people actually hit. Find yours.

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
`run` skips them. INSDC accessions are fetchable; figshare/zenodo rows are
discovery-only pointers (flagged in the `fetchable` column) that `run` can't
retrieve yet — `--insdc-only` filters the list to just the retrievable ones.

`--target` and `--min-rounds` search only the ENA fields that were enriched by
hand, which are filled for few rows: a miss does not mean there is no data. The
curated targets are in the [curated metadata layer](#curated-metadata-layer).

> **PRJNA321551 (CCR7).** Runs SRR3510043–SRR3510053 (library names
> `aptasim_roundN`) are AptaSim-simulated reads, not HeLa cell-SELEX, and share
> the BioSample of the real runs. Fetch the deposit, then run `detect` and
> `extract` with a round map listing only SRR3510035–SRR3510042.

### "I only have my own local FASTQs"

`run` is for accessions; for files already on disk, drive the stages yourself.
This is also how you inspect an intermediate or re-extract with corrected
primers:

```bash
# detect needs a round map: it infers the boundary on the earliest round and checks it on the others
printf 'file\tround_number\nround_00.fastq.gz\t0\nround_01.fastq.gz\t1\nround_02.fastq.gz\t2\n' > rounds.tsv

selexprep detect round_00.fastq.gz round_01.fastq.gz round_02.fastq.gz \
    --round-map rounds.tsv --outdir ./out

selexprep extract round_00.fastq.gz round_01.fastq.gz round_02.fastq.gz \
    --library-report ./out/library_report.json --round-map rounds.tsv --outdir ./out

for r in 0 1 2; do
    selexprep count ./out/round_$(printf '%02d' $r)/extracted.fasta.gz --round R$r --outdir ./out
done

selexprep qc ./out/selexprep_manifest.json
```

The round numbers in the `for` loop must match `rounds.tsv`. The round map is
a tab-separated file with the header `file<TAB>round_number` and one line per
FASTQ; files are matched by file name only, so input file names must be unique
([details](https://github.com/marcorotanegroni/selexprep/blob/main/docs/cli.md#round-map)). The runnable, annotated version of
exactly this path is
[`examples/01_offline_toy_pipeline.ipynb`](https://github.com/marcorotanegroni/selexprep/blob/main/examples/01_offline_toy_pipeline.ipynb);
every flag is in the [CLI reference](https://github.com/marcorotanegroni/selexprep/blob/main/docs/cli.md). To get a table across
rounds, see **After counting** below.

Input FASTQ files can be gzip-compressed or not. Files that share a
`round_number` are pooled into one `round_NN/`; to keep replicates apart, run
`extract` and `count` once per replicate, each with its own round map and
`--outdir`, reusing the same `library_report.json`.

### Using your own reads: what to check

`detect` infers the primers from the reads alone, so look at what it called
before counting anything:

```bash
python -c "import json; r = json.load(open('out/library_report.json')); print({k: r[k] for k in ('status', 'extraction_mode', 'orientation', 'primer_5p', 'primer_3p', 'n_length_mode')})"
```

`primer_5p`, `primer_3p` and `n_length_mode` (the most common random-region
length) should match your library design. Three situations are common on real
runs.

**Reads longer than the construct.** If the read length exceeds 5' constant +
random region + 3' constant, the reads run into the sequencing adapter.
`detect` can then call the adapter as the 3' primer, or report a one-sided
`extraction_mode` (`FIVE_PRIME_ONLY`, `THREE_PRIME_ONLY`), whose
`partial_*_extracted.fasta.gz` output keeps the other constant and the adapter.
`detect` warns when a called primer contains adapter sequence or when the mode
is one-sided, but do not rely on the warning alone: an `n_length_mode` longer
than your random region, or a `primer_3p` that is not your 3' constant, means
you should give your own primers:

```bash
selexprep extract round_*.fastq.gz \
    --library-report ./out/library_report.json --round-map rounds.tsv \
    --override-primer-5p ATCCAGAGTGACGCAGCATTGC \
    --override-primer-3p TGGACACGGTGGCTTAGTCAA \
    --extraction-mode BOTH_PRIMERS_SINGLE_READ \
    --outdir ./out
```

- Write both primers as they read in the FASTQ, left to right. The 3' primer is
  what follows the random region in the read; a reverse primer as ordered is its
  reverse complement. `extract` warns when a supplied primer is in under 5% of
  the reads, and says so if its reverse complement is there instead.
- A primer override replaces a primer but keeps the report's `extraction_mode`.
  If `detect` reported a one-sided mode, `extract` would still trim one side
  only (it warns): `--extraction-mode BOTH_PRIMERS_SINGLE_READ` makes it trim
  both. The other values are `FIVE_PRIME_ONLY`, `THREE_PRIME_ONLY` and
  `PAIRED_END_SPLIT_PRIMERS`.
- Without `--rebuild`, these outputs go to `./out/overridden/` and the first
  extraction in `./out` is kept: count and QC them there, with
  `selexprep count ./out/overridden/round_00/extracted.fasta.gz --round 0 --outdir ./out/overridden`
  once per round, then `selexprep qc ./out/overridden/selexprep_manifest.json`.
  With `--rebuild`, the extraction in `./out` is replaced, but the old
  `round_NN/counts.parquet` and `qc/` are not: run `count` again for every
  round, then `qc`.

**Reads in both orientations.** Ligation-based preps sequence each molecule
from either end. With `orientation: MIXED`, `extract` keeps the reads in the
forward orientation and drops the others: `strand_report.tsv` counts both, and
`qc` raises `strand_mix`. With an even mix and no early round to anchor on,
`detect` returns `UNABLE_TO_INFER`. To keep both orientations, trim with
cutadapt directly and count the result:

```bash
cutadapt --revcomp -g "ATCCAGAGTGACGCAGCATTGC...TGGACACGGTGGCTTAGTCAA" \
    --discard-untrimmed -o round_00.trimmed.fastq.gz round_00.fastq.gz
selexprep count round_00.trimmed.fastq.gz --from-pretrimmed-fastq --round 0 --outdir ./out
```

**After counting.** Each `round_NN/counts.parquet` has one row per unique
sequence: `sequence`, `reads`, `rank` (1 = most reads) and `rpm` (reads per
million extracted reads in that round). The file has no round column: the round
is the `NN` of its `round_NN/` folder. To follow sequences across rounds, save
this as `top_enriched.py` and run it with the Python where selexprep is
installed:

```python
from pathlib import Path

import numpy as np
import pandas as pd

outdir = Path("out")  # after `run`: Path("out/<ACCESSION>")
files = sorted(outdir.glob("round_[0-9]*/counts.parquet"))
reads = pd.DataFrame(
    {f"reads_R{int(f.parent.name[6:])}": pd.read_parquet(f).set_index("sequence")["reads"] for f in files}
).fillna(0).astype(int)
total = reads.sum()
first, last = reads.columns[0], reads.columns[-1]
reads["log2_enrichment"] = np.log2(
    ((reads[last] + 0.5) / total[last]) / ((reads[first] + 0.5) / total[first])
)
reads.sort_values("log2_enrichment", ascending=False).head(20).to_csv("top_enriched.csv")
```

It compares the last round with the first, with a pseudocount of half a read,
and writes a CSV that opens in Excel. Sequencing errors create near-copies of
abundant sequences, so rows that differ by one or two bases from a
higher-ranked row are usually the same aptamer: cluster them (for example with
FASTAptameR) before calling families.

`qc/flags.yaml` lists what `qc` found suspicious:

| Flag | Raised when |
|---|---|
| `low_total_reads` | a round has fewer than 10,000 reads |
| `low_primer_match` | the primers are found in too few reads |
| `adapter_contamination_high` | a known sequencing adapter is in more than 5% of the reads |
| `strand_mix` | more than 20% of a round's reads are in the reverse orientation |
| `n_length_variation_across_rounds` | the rounds have more than two different most-common random-region lengths |
| `unexpected_rarefied_diversity_increase` | diversity at equal depth goes up in a later round |
| `extraction_mode_changed_across_rounds` | datasets of one project were extracted in different modes |
| `requires_read_merging_for_full_insert` | the primers are split between R1 and R2 |

### "My reads are paired-end (R1 + R2)"

Common for modern Illumina SELEX — and **handled for you from an accession**:
`run` detects the paired layout at fetch time and threads R2 through with no
extra flags. By hand on local files, list **both** R1 and R2 files in the round
map, pass the R1 files as arguments and each R2 file with its own `--paired-r2`,
one R2 per R1:

```bash
printf 'file\tround_number\nr0_R1.fastq.gz\t0\nr0_R2.fastq.gz\t0\nr1_R1.fastq.gz\t1\nr1_R2.fastq.gz\t1\n' > rounds.tsv

selexprep detect r0_R1.fastq.gz r1_R1.fastq.gz \
    --paired-r2 r0_R2.fastq.gz --paired-r2 r1_R2.fastq.gz \
    --round-map rounds.tsv --outdir ./out

selexprep extract r0_R1.fastq.gz r1_R1.fastq.gz \
    --paired-r2 r0_R2.fastq.gz --paired-r2 r1_R2.fastq.gz \
    --library-report ./out/library_report.json --round-map rounds.tsv --outdir ./out
```

If the 5' primer sits on R1 and the 3' on R2, `detect` reports
`extraction_mode: PAIRED_END_SPLIT_PRIMERS` and `extract` writes the two trimmed
sides separately (`partial_5p_extracted_R1…` + `partial_3p_extracted_R2…`). It
stops there on purpose: stitching the sides into one full-length insert is **read
merging, not yet implemented**, so `count`/`qc` are skipped for split-primer rounds
rather than counting half-inserts.

### "I only have the final enriched pool (a single round)"

The common case — HT-SELEX is costly, so many experiments sequence only the
final pool. `selexprep` still works; pass a one-row round map:

```bash
printf 'file\tround_number\nfinal_pool.fastq.gz\t0\n' > rounds.tsv
selexprep detect final_pool.fastq.gz --round-map rounds.tsv --outdir ./out
```

The one difference: **confidence is capped at `MEDIUM`**, because cross-round
persistence (the strongest SELEX-specific primer signal) needs ≥2 rounds.
`detect` warns and falls back to within-round signals (primer match rate, flank
position, low-entropy region, adapter blacklist). Verify the inferred primers
before trusting extraction — or, if you designed the library and know the
primers, pass them with `--override-primer-5p/3p` and extraction uses yours.
The status stays `MEDIUM`, as for every manual override; your primers are
recorded under `parameters` in the manifest.

### "detect returned UNABLE_TO_INFER"

By design, `extract` then **refuses rather than guessing**. Supply the primers
explicitly:

```bash
selexprep extract round_*.fastq.gz \
    --library-report ./out/library_report.json --round-map rounds.tsv \
    --override-primer-5p GGTAATACGACTCACTATAGGG \
    --override-primer-3p CCATGCATGCATGCATGCAT \
    --rebuild --outdir ./out
# With --rebuild the outputs go to ./out; without it, to ./out/overridden/ so an
# earlier extraction is kept. If ./out already holds an extraction, --rebuild also
# writes extract_diff.tsv comparing it with the new one, round by round.
```

Then run `count` for every round and `qc` on the new extraction, as in
[Reads longer than the construct](#using-your-own-reads-what-to-check):
`--rebuild` does not replace counts or QC from an earlier extraction.

You can also edit `library_report.json` by hand and re-run without overrides.

> **Multiplexed deposit** (several samples or targets pooled in one FASTQ)?
> `selexprep` doesn't split them automatically — pass a `--sample-sheet` to
> `extract` in place of `--round-map`.

## CLI reference

The core pipeline is `inspect → fetch → detect → extract → count → qc`; `run`
batches it and `catalog` browses the discovery catalog. Every command supports
`--help`; full reference in [`docs/cli.md`](https://github.com/marcorotanegroni/selexprep/blob/main/docs/cli.md), with
[exit codes and output streams](https://github.com/marcorotanegroni/selexprep/blob/main/docs/cli.md#exit-codes-and-output-streams)
for scripts and workflow managers.

| Command | What it does |
|---|---|
| `selexprep inspect <ACC>` | ENA metadata preview — runs with read and base counts, `library_strategy` (SRA verbatim), file sizes (MD5s in `inspect.json`). No download. |
| `selexprep fetch <ACC> --outdir OUT` | Download FASTQ + auto-populate `rounds.tsv`. Unassigned runs go to `round_unknown/` only with `--allow-manual-review`. |
| `selexprep detect <fastq...> --round-map rounds.tsv --outdir OUT` | Auto-infer primers + library structure → `library_report.json`. |
| `selexprep extract <fastq...> --library-report LR.json --round-map rounds.tsv --outdir OUT` | Cutadapt trim + per-round FASTA + manifest; reads of a library sequenced on the reverse strand (`orientation: REVERSE`) are reverse-complemented first. Accepts `--paired-r2`, `--sample-sheet`, `--override-primer-{5p,3p}`, `--extraction-mode`, `--rebuild`. |
| `selexprep count <extracted.fasta.gz> --round R0 --outdir OUT` | FASTA → `counts.parquet` (sequence, reads, rank, RPM). |
| `selexprep qc <manifest> --outdir OUT` | Depth-aware suspicion flags (YAML) + 4 PNG plots. |
| `selexprep run <accessions.tsv> --outdir OUT [--resume]` | Batch driver across many accessions; emits `run_summary.tsv` + per-accession outputs. |
| `selexprep catalog list \| show \| version \| refresh` | Browse / refresh the bundled discovery catalog (240 entries; `refresh` hits live ENA). |

## Full output layout

After a complete single-dataset run:

```
out/
├── library_report.json            # primer inference + extraction_mode
├── selexprep_manifest.json        # reproducibility anchor
├── trim_reports.json              # cutadapt argv + n_in/n_out per round
├── strand_report.tsv              # only if orientation ∈ {MIXED, REVERSE}
├── extract_diff.tsv               # only with --rebuild + --override-primer-*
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

Output filenames deliberately distinguish full inserts (`extracted.fasta.gz`)
from one-sided partials (`partial_5p_…` / `partial_3p_…`) so downstream ML
pipelines never accidentally mix them.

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
| ht-selex-demo | ✗ | ✗ — Illumina adapters only (a trap `selexprep` guards against via `known_adapter_hits`) | ✗ |
| nf-core | ✗ (no SELEX pipelines exist) | — | — |
| **`selexprep`** | ✓ — INSDC (figshare/Zenodo deferred) | ✓ — positional conservation, checked across rounds + adapter blacklist | ✓ — explicit `LibraryReport.status` ∈ {HIGH, MEDIUM, LOW, UNABLE_TO_INFER} |

The core inference idea: **the constants are conserved at a fixed position in
every read, while the random region is still diverse in the earliest round.**
`detect` places the boundary where positional conservation falls in the earliest
round provided, keeps only the part of the constant that every round shares, and
scores the call by its consistency, persistence across rounds, match rate and
adapter matches. It reports its confidence in a typed `LibraryReport` (pydantic,
strict-mypy) with explicit
`extraction_mode`, `read_source`, `required_action`, `full_insert_recovered`,
and `status`. `status` rates how well the reads support the inferred primers, not
a verified boundary: sequence conserved inside the random region itself can be
taken for constant (see [Known limits](docs/library-report.md#known-limits)).

**Benchmark headline:** *on a curated, paper-grounded set, `selexprep` recovers
SELEX primers directly from raw reads — with none supplied — and fails safe (no
fabricated primers) where inference is ambiguous.* See
[Benchmarks](#benchmarks).

## What selexprep ships

`catalog` (240 public SELEX entries: 127 INSDC + 113 figshare/Zenodo
passthrough; documented exclusions in `bioprojects_excluded.csv`) · `inspect`
(ENA metadata preview) · `fetch` (accession download with relaxed
partial-parseability contract) · `detect` (primer inference) · `extract`
(cutadapt-driven trimming + paired-end + strand handling) · `count` (per-round
unique sequences) · `qc` (suspicion flags + 4 PNG plots) · `run` (batch driver
with `--resume`).

Catalog discovery completeness is **auditable** via
`benchmarks/catalog_completeness_audit.py` (it re-queries live ENA): as of the
v0.2.1 snapshot (2026-07-03) every ENA-typed-SELEX study is accounted for —
either included, or documented in `bioprojects_excluded.csv` (mis-labeled and
gSELEX/genomic-fragment variants). Because ENA grows over time, the audit is the
source of truth rather than a frozen percentage.

**Not yet implemented** (deferred to a future release): read merging for
paired-end full-insert recovery · multiplex auto-detection (currently needs a
user-supplied sample sheet) · figshare/Zenodo fetch backends ·
`SELEXPREP_CATALOG_PATH` env var for user-supplied catalogs · AnnData export ·
BibTeX auto-citation · library-type classification.

## Curated metadata layer

**Curated metadata layer** (`selexprep.catalog.load_metadata` /
`load_metadata_records`) — each of the 240 catalog deposits ships with curated
experimental metadata: `study_type`, `target`, `target_class`, `chemistry`,
`n_random`, `n_rounds`, `selection_format`, `counter_selection` (240 × 8 = 1920
cells, 1491 populated). Built by **two
independent LLM extractions** (Claude + Codex/GPT), reconciled, with **every value
source-cited** (evidence quote + DOI/URL + location); where the two extractions
disagreed, both readings are kept. Bundled as `curated_metadata.json` (canonical,
provenance-rich) + `curated_metadata.csv` (flat view) under `catalog/data/`, accessed
via the API above. Each value records whether the two extractions agreed, one
found it, or a disagreement was resolved against the sources; agreement is
recorded as concordance, not as verification. The extraction contract, both raw arms, and the reconciliation
live under `benchmarks/dual_extraction/` in the source repository.

## What selexprep does *not* do

By design — these are handled by mature tools that consume `selexprep`'s outputs:

| Step | Use |
|---|---|
| Clustering | FASTAptameR |
| Motif discovery | MEME · RaptGen-UI |
| Sequence–structure motif scoring, aptamer ranking | APTANI2 — takes the raw FASTQ of one round, not the extracted FASTA, with the flanking constants and read length as parameters; `detect` reports both |
| Binding-affinity prediction | RaptGen · DeepSELEX · AptaTrans |
| 3D structure | ViennaRNA · RNAfold |
| Aptamer design | MAWS · RNAtranslator |
| Read merging (paired-end full-insert recovery) | bbmerge · vsearch · pear (planned hook) |

## Determinism + reproducibility

All `.fasta.gz`, `.tsv`, and `.json` outputs are **byte-deterministic** given
the same `--sampling-seed`: gzip headers use `mtime=0`, JSON keys are sorted
(int keys in numeric order), TSV rows are sorted. Two runs with identical inputs
+ seed produce identical SHA256s; the manifest's `output_sha256` is the audit
anchor. The one exception is `trim_reports.json`, which records the cutadapt
command with its file paths, so its hash also depends on the output directory.

Parquet hashes are **advisory** (not guaranteed across pyarrow versions — the
manifest pins `pyarrow_version` instead). PNG plots are **informational**
(matplotlib output isn't byte-deterministic) and don't contribute to
`output_sha256`.

## Benchmarks

Benchmarks under [`benchmarks/`](https://github.com/marcorotanegroni/selexprep/blob/main/benchmarks/README.md):

- **Tier 1 — primer-recovery scorecard** (`Snakefile` + `ground_truth.tsv`):
  curated primer-recovery validation against paper-reported primers (N=21
  source-verified accessions, modality-diverse, in three arms: 7 recovery,
  8 pre-trimmed specificity controls, 6 adapter controls),
  reported as a per-deposit table.
- **Semi-synthetic benchmark** (`synthetic/`): real random regions placed
  between the published constants of other libraries, so the true boundary is
  known in every read. 52 conditions (constant length, sequencing errors,
  run-specific tags, adapters, rounds provided, a dominant clone, depth, …);
  the design and expectations were registered before any library was
  generated, and the test set was run once at a frozen version.
- **Tier 2 — corpus audit** (`audit.smk`): corpus utility audit over a random sample
  of audit-eligible INSDC catalog rows. Shipped artifacts under
  `benchmarks/audit_results/`; the reproducibility envelope (catalog version +
  sample sha256 + seed) is committed.
- **Catalog completeness audit** (`catalog_completeness_audit.py`): re-runnable
  script diffing `bioprojects.csv` against ENA's `library_strategy="SELEX"` set,
  so coverage can be re-verified against a current, dated snapshot rather than a
  frozen figure (ENA grows over time).

## Development

```bash
uv sync --extra dev                  # from a clone: installs selexprep + test tools
uv run pytest                       # full suite + 1 reserved xfail
uv run ruff check src/ tests/
uv run ruff format --check src/ tests/
uv run mypy src/                     # strict on library.report
```

CI matrix: Python 3.10 / 3.11 / 3.12.

## Citation

If you use selexprep, cite the archived release you ran:
[doi:10.5281/zenodo.21240947](https://doi.org/10.5281/zenodo.21240947) resolves to
the latest version and lists the DOI of every release (0.4.8 is
[doi:10.5281/zenodo.24427025](https://doi.org/10.5281/zenodo.24427025)). Citation metadata is in [`CITATION.cff`](https://github.com/marcorotanegroni/selexprep/blob/main/CITATION.cff).

## License

MIT. See [`LICENSE`](https://github.com/marcorotanegroni/selexprep/blob/main/LICENSE). Full development log in [`CHANGELOG.md`](https://github.com/marcorotanegroni/selexprep/blob/main/CHANGELOG.md).
