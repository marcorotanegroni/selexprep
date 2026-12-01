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
`UNABLE_TO_INFER`. An early round, while the pool is still diverse, gives the
best call; a single round caps the status at `MEDIUM`. Rounds pooled in one
FASTQ with a 5' barcode need `extract --sample-sheet`. Reads already trimmed to
the random region go straight to `count --from-pretrimmed-fastq`. Paired-end
reads with the two constants on different mates are trimmed but not merged.

> **Status — beta.** The core accession/local-FASTQ preprocessing pipeline is
> feature-complete and CI-tested (Python 3.10–3.13). The CLI commands and
> the primary output schemas (`library_report.json`, `selexprep_manifest.json`,
> `counts.parquet`) are treated as **stable within the 0.x series**; experimental
> features are listed separately. See
> [`STABILITY.md`](https://github.com/marcorotanegroni/selexprep/blob/main/STABILITY.md)
> for the full stable-vs-experimental surface.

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
| `round_NN/counts.parquet` | unique sequences per round (reads, rank, RPM: reads per million extracted reads of that round) |
| `qc/flags.yaml` + 4 PNGs | depth-aware QC flags + diagnostic plots |
| `selexprep_manifest.json` | reproducibility manifest written by `extract`: input and extraction-output hashes, dependency versions, extract parameters; `count` and `qc` do not update it |

A corpus-level `out/run_summary.tsv` spans every accession; its `status` is `OK`
when every stage ran ([other values](https://github.com/marcorotanegroni/selexprep/blob/main/docs/batch.md#run_summarytsv)).
If a batch is
interrupted, re-run the **same** command with `--resume` and finished datasets
are skipped.

> **Watch it run, offline, in under a minute.**
> [`examples/01_offline_toy_pipeline.ipynb`](https://github.com/marcorotanegroni/selexprep/blob/main/examples/01_offline_toy_pipeline.ipynb)
> executes the full `detect → extract → count → qc` path on a tiny synthetic
> library — no network, no accession, no HPC. It's the fastest way to *see* what
> each stage produces before pointing the tool at real data.

## Common situations

The situations people actually hit. Find yours; the details are in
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
pointers. `--target` and `--min-rounds` search catalog columns entered by hand
for only a few rows, so a miss does not mean there is no data: search the
curated target, random-region length and rounds of every deposit from Python
([example](https://github.com/marcorotanegroni/selexprep/blob/main/docs/cli.md#catalog-columns)).

> **PRJNA321551 (CCR7), about 22 GB.** Runs SRR3510043–SRR3510053 (library
> names `aptasim_roundN`) are AptaSim-simulated reads, not HeLa cell-SELEX, and
> share the BioSample of the real runs, so `fetch` puts both in the same rounds.
> Do not use `run` on it: after `fetch`, run `detect` and `extract` on the
> FASTQs of SRR3510035–SRR3510042 only, with a round map that lists only those
> files.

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
The runnable, annotated version of this path is
[`examples/01_offline_toy_pipeline.ipynb`](https://github.com/marcorotanegroni/selexprep/blob/main/examples/01_offline_toy_pipeline.ipynb).

### Using your own reads: what to check

Right after `detect`, before `extract`, check what it called. It prints the
`status`, the `extraction_mode`, the called `primer_5p` and `primer_3p`, the
most common random-region length (`n_length_mode`) and the orientation (also in
`out/library_report.json`).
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
usually warns, but an `n_length_mode` longer than your random region, or a
`primer_3p` that is not your 3' constant, is enough reason to give your own
primers, written as they read in the FASTQ from left to right:

```bash
# replace both sequences with your own 5' and 3' constants
selexprep extract round_*.fastq.gz \
    --library-report ./out/library_report.json --round-map rounds.tsv \
    --override-primer-5p ATCCAGAGTGACGCAGCATTGC \
    --override-primer-3p TGGACACGGTGGCTTAGTCAA \
    --extraction-mode BOTH_PRIMERS_SINGLE_READ \
    --outdir ./out
```

Without `--rebuild`, these outputs go to `./out/overridden/` and `./out` is
kept: run the `count` loop and `qc` above with `./out/overridden` in place of
`./out` (and use it as `outdir` under After counting). If `./out` holds no
extraction yet, add `--rebuild`: nothing is replaced and the outputs go straight
to `./out`, so the commands above work as written. Over an earlier extraction,
`--rebuild` replaces it in `./out` but not the old counts and `qc/`: run the
`count` loop and `qc` again. Reads in both orientations, the QC flags and the status
thresholds are in
[Your own reads](https://github.com/marcorotanegroni/selexprep/blob/main/docs/own-reads.md).

### After counting

Each `round_NN/counts.parquet` has one row per unique sequence: `sequence`,
`reads`, `rank` (1 = most reads) and `rpm` (reads per million extracted reads
in that round). The round is the `NN` of its `round_NN/` folder. Only
`BOTH_PRIMERS_SINGLE_READ` counts are random regions: check `extraction_mode` in
the folder's `selexprep_manifest.json` first. To rank sequences by enrichment
across rounds, save this as `top_enriched.py` in the folder that holds `out/`
and run `python top_enriched.py` with selexprep's environment active (any Python
with pandas and pyarrow works). It writes the top 20 rows to
`top_enriched.csv`; change `.head(20)` to keep more:

```python
from pathlib import Path

import numpy as np
import pandas as pd

outdir = Path("out")  # the folder you ran count into: out/overridden after an override without --rebuild, out/<ACCESSION> after run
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

It compares the last round with the first, with a pseudocount of half a read,
and writes a CSV that opens in Excel. Sequencing errors create near-copies of
abundant sequences, so rows that differ by one or two bases from a
higher-ranked row are usually the same aptamer: cluster them (for example with
FASTAptameR) before calling families. To hand the counts to FASTAptameR, MEME,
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
and does not merge them, so do not count them. If R1 and R2 overlap, merge each
pair first (for example with vsearch) and run selexprep on the merged reads as
single-end; pairs that do not overlap cannot be merged:
see [Paired-end reads](https://github.com/marcorotanegroni/selexprep/blob/main/docs/own-reads.md#paired-end-reads).

### "I only have the final enriched pool (a single round)"

Many experiments sequence only the final pool. `selexprep` still works; pass a
one-row round map:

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
Otherwise supply your constants (from your design or the publication;
`selexprep catalog show ACC` prints `paper_doi` when known), then run `count`
for every round and `qc`:

```bash
# replace both sequences with your own 5' and 3' constants
selexprep extract round_*.fastq.gz \
    --library-report ./out/library_report.json --round-map rounds.tsv \
    --override-primer-5p GGTAATACGACTCACTATAGGG \
    --override-primer-3p CCATGCATGCATGCATGCAT \
    --rebuild --outdir ./out
```

`run` has no primer options: for an accession it left at `EXTRACT_REFUSED`, see
[Continuing an accession by hand](https://github.com/marcorotanegroni/selexprep/blob/main/docs/batch.md#continuing-an-accession-by-hand).

> **Rounds pooled in one FASTQ** with a 5' barcode on R1? `selexprep` doesn't
> split them automatically: pass a `--sample-sheet` to `extract` in place of
> `--round-map`
> ([format and steps](https://github.com/marcorotanegroni/selexprep/blob/main/docs/cli.md#multiplexed-fastq)).

## CLI reference

The core pipeline is `inspect → fetch → detect → extract → count → qc`; `run`
batches it and `catalog` browses the discovery catalog. Every command supports
`--help`; full reference in [`docs/cli.md`](https://github.com/marcorotanegroni/selexprep/blob/main/docs/cli.md), with
[exit codes and output streams](https://github.com/marcorotanegroni/selexprep/blob/main/docs/cli.md#exit-codes-and-output-streams)
for scripts and workflow managers.

| Command | What it does |
|---|---|
| `selexprep inspect <ACC>` | ENA metadata preview — runs with read and base counts, `library_strategy` (SRA verbatim), file sizes (with `--outdir`, MD5s go to `inspect.json`). No download. |
| `selexprep fetch <ACC> --outdir OUT` | Download FASTQ + auto-populate `rounds.tsv`. Unassigned runs go to `round_unknown/` only with `--allow-manual-review`. |
| `selexprep detect <fastq...> --round-map rounds.tsv --outdir OUT` | Auto-infer primers + library structure → `library_report.json`. |
| `selexprep extract <fastq...> --library-report LR.json --round-map rounds.tsv --outdir OUT` | Cutadapt trim + per-round FASTA + manifest; reads of a library sequenced on the reverse strand (`orientation: REVERSE`) are reverse-complemented first. Accepts `--paired-r2`, `--sample-sheet`, `--override-primer-{5p,3p}`, `--extraction-mode`, `--rebuild`. |
| `selexprep count <extracted.fasta.gz> --round 0 --outdir OUT` | FASTA → `counts.parquet` (sequence, reads, rank, RPM). |
| `selexprep qc <manifest> [--outdir DIR]` | Depth-aware suspicion flags (YAML) + 4 PNG plots, in `qc/` next to the manifest unless `--outdir` is given. |
| `selexprep run <accessions.tsv> --outdir OUT [--resume]` | Batch driver across many accessions; emits `run_summary.tsv` + per-accession outputs. |
| `selexprep catalog list \| show \| version \| refresh` | Browse / refresh the bundled discovery catalog (240 entries; `refresh` hits live ENA). |

## Full output layout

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

The extracted FASTA names distinguish full inserts (`extracted.fasta.gz`) from
one-sided partials (`partial_5p_…` / `partial_3p_…`). `counts.parquet` has the
same name and columns in every mode, so before using the counts check
`extraction_mode` in the `selexprep_manifest.json` of the same output
directory: only `BOTH_PRIMERS_SINGLE_READ` counts are random regions.

After `run`, `out/<ACCESSION>/` also holds what `fetch` wrote: `rounds.tsv`
(which run became which round), `fetch_metadata.json`, and the downloaded
FASTQs inside each `round_NN/`; delete those yourself when done. Column types of
`counts.parquet` and every manifest field are in the
[output files reference](https://github.com/marcorotanegroni/selexprep/blob/main/docs/api.md).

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
taken for constant (see
[Known limits](https://github.com/marcorotanegroni/selexprep/blob/main/docs/library-report.md#known-limits)).

**Benchmark.** On 7 deposits whose library is documented in a paper, `detect`
reproduced both published constants exactly on 4 and partially on 3 in the
pre-specified run (v0.4.1); after a fix found on the same deposits (in-sample),
exactly on 5 and partially on 2. The random-region length was exact on all 6
measurable deposits, and it made no primer call on 14 negative controls (8
pre-trimmed, 6 adapter). See
[Benchmarks](https://github.com/marcorotanegroni/selexprep#benchmarks).

## The catalog

`catalog` lists 240 public SELEX entries: 127 INSDC deposits that `fetch` can
download and 113 figshare/Zenodo pointers, with documented exclusions in
`bioprojects_excluded.csv`. Catalog discovery completeness is **auditable** via
`benchmarks/catalog_completeness_audit.py` (it re-queries live ENA): as of the
v0.2.1 snapshot (2026-07-03) every ENA-typed-SELEX study is accounted for —
either included, or documented in `bioprojects_excluded.csv` (mis-labeled and
gSELEX/genomic-fragment variants). Because ENA grows over time, the audit is the
source of truth rather than a frozen percentage.

**Not yet implemented:** read merging for paired-end full-insert recovery,
barcode inference, figshare/Zenodo downloads and user-supplied catalogs; see the
[roadmap](https://github.com/marcorotanegroni/selexprep/blob/main/docs/roadmap.md)
for the rest.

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
| Sequence–structure motif scoring, aptamer ranking | APTANI2 — takes the raw FASTQ of one round, not the extracted FASTA, with the flanking constants and read length as parameters; `detect` reports the constants (`primer_5p`, `primer_3p`); the read length is that of your FASTQ (for an accession, `inspect` lists bases and reads per run) |
| Binding-affinity prediction | RaptGen · DeepSELEX · AptaTrans |
| 3D structure | ViennaRNA · RNAfold |
| Aptamer design | MAWS · RNAtranslator |
| Read merging (paired-end full-insert recovery) | bbmerge · vsearch · pear: merge first, then run selexprep as single-end |

## Determinism + reproducibility

All `.fasta.gz`, `.tsv` and `.json` outputs are **byte-deterministic** for the
same inputs and `--sampling-seed` (gzip headers use `mtime=0`, JSON keys and
TSV rows are sorted); the manifest's `output_sha256` is the audit anchor.
`trim_reports.json` and `selexprep_manifest.json` record file paths, so they
also change with the input and output paths. `counts.parquet` is not hashed:
Parquet bytes can differ between pyarrow versions, so the manifest records
`pyarrow_version` instead. PNG plots are informational and are not hashed.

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
