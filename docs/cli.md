# CLI reference

The core pipeline is `inspect → fetch → detect → extract → count → qc`; `run`
batches it and `catalog` browses the bundled discovery catalog. Every command
supports `--help`; `selexprep --version` prints the version. In the synopses below,
values after an option name are its defaults (`--timeout-s 30`).

## `inspect` — preview an accession (no download)

```bash
selexprep inspect <ACCESSION> [--outdir DIR] [--timeout-s 30]
```

ENA/SRA/DDBJ metadata only: BioProject, study title, `library_strategy`, and the
runs with read and base counts and file sizes, then the total size of the FASTQ
files. With `--outdir`, also writes `inspect.json` (including file MD5s). Round
assignment happens in `fetch`.

## `fetch` — download FASTQ + round map

```bash
selexprep fetch <ACCESSION> --outdir OUT [--backend ena|auto|kingfisher|sra] [--allow-manual-review] [--dry-run] [--timeout-s 30]
```

Writes `OUT/rounds.tsv` (the [round map](#round-map) for `detect` and
`extract`), per-round FASTQs under `OUT/round_NN/`, and
`OUT/fetch_metadata.json`. The round of each run is read from its ENA metadata
(`sample_attributes`, `sample_title`, `library_name`, `experiment_title`).

- `--backend`: `ena` (default) downloads from ENA only and fails if ENA cannot
  serve a file. `auto` tries ENA, then kingfisher, then sra-toolkit, using the
  last two only if they are installed. `kingfisher` and `sra` use only that
  tool. kingfisher and sra-toolkit are GPL-3.0 tools that you install
  separately; they must be on `PATH`.
- `--dry-run` downloads no FASTQ: it prints the plan, with the round each run
  gets and the total size to download, and writes `rounds.tsv` and
  `fetch_metadata.json`. Before running, check the total size, how many
  rounds got a number (one round caps the status at `MEDIUM`) and whether the
  earliest round is there: inference works best on an early, diverse round.
- In the plan each run shows `SRR -> round N (CONFIDENCE, field)`: the
  metadata field the round number was read from and how directly (`HIGH` or
  `MEDIUM`). Runs with no round number are shown as unassigned. This rates the
  round number only; it is not the `LibraryReport` `status` that `detect`
  gives later.
- Runs without a round number are skipped, and `fetch` lists them in a
  warning. The download is refused only when no run has one (see below). With
  `--allow-manual-review` the unassigned runs are downloaded into
  `OUT/round_unknown/` and listed in `OUT/manual_review.tsv`, never in
  `rounds.tsv`.
- `fetch` warns when one round holds runs from different BioSamples or
  libraries: `count` pools every run of a round, which is right for replicates
  of one selection and wrong for parallel selections.
- Re-running `fetch` into the same `--outdir` skips runs whose FASTQs are
  already there and valid, and downloads partial or corrupt ones again; the
  `ena` backend checks each file against ENA's MD5. Where compute nodes have
  no internet, run `fetch` on a node that does, then run the other stages on
  `OUT/rounds.tsv`.

### When `fetch` refuses: no round number in the metadata

Many small deposits do not name the round of each run in a field `fetch` can
read. `fetch` (and `run`, as `FETCH_REFUSED`) then stops before downloading.
To go on, assign the rounds yourself:

1. Download the runs into `round_unknown/`:

    ```bash
    selexprep fetch ACC --outdir OUT --allow-manual-review --dry-run   # writes manual_review.tsv, no download
    selexprep fetch ACC --outdir OUT --allow-manual-review             # downloads to OUT/round_unknown/
    ```

    `OUT/manual_review.tsv` lists each downloaded FASTQ with the columns
    `file`, `srr`, `parser_notes`, `sample_title` and `library_name`.
    `OUT/rounds.tsv` is empty apart from its header.

2. Write a round map (here `my_rounds.tsv`): copy the `file` column of
   `manual_review.tsv` and add `round_number`, taken from `sample_title`,
   `library_name` or the publication. Leave out the files you cannot assign.

    ```text
    file	round_number
    SRR0000001.fastq.gz	0
    SRR0000002.fastq.gz	3
    ```

3. Run the stages on the files you listed:

    ```bash
    selexprep detect OUT/round_unknown/SRR0000001.fastq.gz OUT/round_unknown/SRR0000002.fastq.gz \
        --round-map my_rounds.tsv --outdir OUT
    selexprep extract OUT/round_unknown/SRR0000001.fastq.gz OUT/round_unknown/SRR0000002.fastq.gz \
        --library-report OUT/library_report.json --round-map my_rounds.tsv --outdir OUT
    for f in OUT/round_[0-9]*/*extracted.fasta.gz; do
        [ -e "$f" ] || continue
        d=$(dirname "$f"); selexprep count "$f" --round "${d##*round_}" --outdir OUT
    done
    selexprep qc OUT/selexprep_manifest.json
    ```

    For paired-end runs (`SRR…_1.fastq.gz` and `SRR…_2.fastq.gz`), list both
    files in the round map, pass the `_1` files as arguments and each `_2` file
    with its own `--paired-r2`.

`run --allow-manual-review` also downloads these runs, but it does not go on to
`detect`: `run_summary.tsv` records the accession as `FETCH_FAILED`. Continue
by hand as above, with `OUT/<ACC>` as `OUT`.

## `detect` — infer primers / library structure

```bash
selexprep detect FASTQ... --round-map rounds.tsv --outdir OUT [--paired-r2 R2]... [--sampling-seed 42] [--max-reads-per-round N]
```

Writes `OUT/library_report.json` and prints `status`, `extraction_mode` and
`required_action`; unless the status is `UNABLE_TO_INFER`, also the primers,
the random-region length (both-primer mode only) and the orientation. Check
them before you go on.
`--round-map` is required (detect infers the boundary on the earliest round);
for fetched data, pass the `rounds.tsv` that `fetch` wrote. Every input file
must be in the round map. `--paired-r2` enables split-primer paired-end
detection: give it once per R2 file, one R2 per R1 in the same order, and list
the R2 files in the round map too. `detect` reads every round into memory
before it subsamples: `--max-reads-per-round` (with `--sampling-seed`) shortens
its run time, not its peak memory. See the
[LibraryReport reference](library-report.md).

## Round map

`detect` and `extract` take the round of each FASTQ from a round map: a
tab-separated file with the header line `file<TAB>round_number` and one line per
FASTQ, R1 and `--paired-r2` files alike.

```text
file	round_number
round_00.fastq.gz	0
round_01.fastq.gz	1
```

`file` is matched by file name only; any directory part is ignored, so input
file names must be unique (if every round is in its own folder as `R1.fastq.gz`,
link or copy them to distinct names first). Files that share a `round_number`
are pooled into one `round_NN/`: round 3 goes to `round_03/`. To keep
replicates apart, run `extract` and `count` once per replicate, each with its
own round map and `--outdir`, reusing the same `library_report.json`. Excel can save
it as *Tab delimited text*. For fetched data, `fetch` writes it as `rounds.tsv`.

## `extract` — trim constants + extract the random region

```bash
selexprep extract FASTQ... --library-report report.json --outdir OUT (--round-map rounds.tsv | --sample-sheet SHEET.tsv) [--paired-r2 R2]... [--override-primer-5p SEQ] [--override-primer-3p SEQ] [--extraction-mode MODE] [--rebuild]
```

Trims via `cutadapt` and writes `round_NN/extracted.fasta.gz` (full inserts) or
`partial_{5p,3p}_extracted*.fasta.gz` (single-side / split), plus
`trim_reports.json` and `selexprep_manifest.json`, and prints the directory it
wrote. `--sample-sheet` replaces `--round-map` for pooled, barcoded FASTQs (see
[Multiplexed FASTQ](#multiplexed-fastq)). If `detect` returned
`UNABLE_TO_INFER`, `extract` refuses unless you supply `--override-primer-*`.

Where the outputs go (an override is `--override-primer-*` or
`--extraction-mode`):

- No override: outputs go to `OUT`. If `OUT` already holds an extraction,
  `extract` stops; `--rebuild` overwrites it.
- Override without `--rebuild`: outputs go to `OUT/overridden/` and the
  extraction in `OUT` is kept; run `count` and `qc` on that folder. If
  `OUT/overridden/` already holds an extraction, `extract` stops: to retry
  with other primers, delete `OUT/overridden` first.
- Override with `--rebuild`: outputs go to `OUT`. Only in this case, when
  `OUT` held an extraction, `extract` also writes `extract_diff.tsv`
  (per-round read counts before and after).
- `--rebuild` only overwrites files with the same names. Files of an earlier
  extraction in another mode stay: delete any `round_NN/partial_*` FASTA it
  left before counting, or the `count` loop counts it too. `round_NN/counts.parquet`
  and `qc/` are not replaced either (`extract` warns about the old counts):
  run `count` for every round again, then `qc`.

Primers are written as they read in the FASTQ, left to right: the 3' primer is
what follows the random region in the read, so a reverse primer as ordered goes
to `--override-primer-3p` reverse-complemented. A primer override keeps the
report's `extraction_mode`; `--extraction-mode` sets it
(`BOTH_PRIMERS_SINGLE_READ`, `FIVE_PRIME_ONLY`, `THREE_PRIME_ONLY`,
`PAIRED_END_SPLIT_PRIMERS`). Use `BOTH_PRIMERS_SINGLE_READ` when you give both
primers and `detect` reported a one-sided mode (see
[Reads longer than the construct](own-reads.md#reads-longer-than-the-construct)).

With `orientation: REVERSE` or `MIXED`, `extract` writes `strand_report.tsv`.
With `REVERSE` it reverse-complements every read before trimming (copies in
`reoriented/`); with `MIXED` it keeps the forward reads and drops the reversed
ones (see [Reads in both orientations](own-reads.md#reads-in-both-orientations)).
Input FASTQ files can be gzip-compressed or not.

### Multiplexed FASTQ

When several rounds were sequenced in one FASTQ and told apart by a barcode at
the start of the read, give `extract` a sample sheet in place of the round map.
It is a tab-separated file with this header and one line per barcode:

```text
srr	r1_path	r2_path	round	barcode
pool1	pooled.fastq.gz		0	ACGTAC
pool1	pooled.fastq.gz		1	TGCAGT
pool1	pooled.fastq.gz		2	CATGCA
```

- `srr` names the pooled run; the demultiplexed files are named after it.
  Lines with the same `srr` are one pooled FASTQ with several barcodes.
- `r1_path` is the pooled FASTQ (R1 for paired-end), `r2_path` its R2, empty
  for single-end. Relative paths are read from the directory you run
  `selexprep` in.
- `round` is the round number the barcode marks; `barcode` is its sequence.

How reads are assigned:

- The barcode is matched at the 5' end of R1, with at most 1 mismatch, and
  removed from R1. R2 is copied unchanged, so pairs stay in step.
- All barcodes of one `srr` must have the same length and differ from each
  other at 3 or more positions; otherwise `extract` stops with an error
  naming the two barcodes.
- Reads that match no barcode go to `OUT/demux/unassigned/<srr>.fastq.gz`
  (`<srr>_1`/`<srr>_2` for paired-end) and are not extracted.
- The demultiplexed reads are written to `OUT/demux/round_NN/<srr>.fastq.gz`,
  then extracted as usual into `OUT/round_NN/`. With an override and no
  `--rebuild`, all of this goes under `OUT/overridden/`.

`extract` still requires FASTQ arguments in this mode, but reads the files
named in the sample sheet; pass the pooled FASTQ.

`detect` has no sample-sheet option, and on the pooled file the barcodes sit
in front of the 5' constant, so it usually misses that constant (for example
`THREE_PRIME_ONLY` at `LOW`). Infer the primers on the demultiplexed reads
instead:

```bash
printf 'file\tround_number\npooled.fastq.gz\t0\n' > pooled_map.tsv   # one-line round map for the pooled file

# 1. Demultiplex: extract with any report detect gave on the pooled file
selexprep detect pooled.fastq.gz --round-map pooled_map.tsv --outdir pool_detect
selexprep extract pooled.fastq.gz --library-report pool_detect/library_report.json \
    --sample-sheet sheet.tsv --outdir demux_tmp

# 2. Copy the demultiplexed files to distinct names: each is named <srr>.fastq.gz
for r in 00 01 02; do
    cp demux_tmp/demux/round_$r/pool1.fastq.gz pool1_round_$r.fastq.gz
done
printf 'file\tround_number\npool1_round_00.fastq.gz\t0\npool1_round_01.fastq.gz\t1\npool1_round_02.fastq.gz\t2\n' > demuxed_map.tsv

# 3. Infer the primers on the demultiplexed reads
selexprep detect pool1_round_0*.fastq.gz --round-map demuxed_map.tsv --outdir out

# 4. Extract again with the new report, into a new output directory
selexprep extract pooled.fastq.gz --library-report out/library_report.json \
    --sample-sheet sheet.tsv --outdir out_final
```

Then run `count` for every round and `qc` on `out_final`. If step 1's `detect`
returns `UNABLE_TO_INFER`, `extract` refuses that report before
demultiplexing: add `--override-primer-3p` with your 3' constant to the step 1
`extract`. The demultiplexed files are then under
`demux_tmp/overridden/demux/`.

## `count` — per-round unique sequences

```bash
selexprep count EXTRACTED.fasta.gz --round N --outdir OUT [--from-pretrimmed-fastq]
```

Writes `OUT/round_NN/counts.parquet`, one row per unique sequence (columns in
the [API reference](api.md#countsparquet)). `--round` takes `2` or `02` (`R2`
is also accepted and means round 2, not read 2). `count` warns when `--round`
differs from the `round_NN/` folder of its input, when the input holds no
reads (it then writes no `counts.parquet`), and when the input is a `partial_*`
file (a note for one-sided files, a warning for split-primer `_R1`/`_R2`
files).

Count `extracted.fasta.gz` or a one-sided `partial_5p_extracted.fasta.gz` /
`partial_3p_extracted.fasta.gz` (its sequences keep the untrimmed constant).
Do not count the split-primer `partial_*_R1` / `_R2` files: they hold
half-inserts, and selexprep does not merge R1 and R2 (`count` warns but still
counts them).

FASTQ input is rejected unless you pass `--from-pretrimmed-fastq`, which counts
a FASTQ whose reads another tool has already trimmed to the random region.
selexprep cannot check that trimming and warns; leftover constants inflate the
unique-sequence counts.

## `qc` — plots + suspicion flags

```bash
selexprep qc MANIFEST.json [--counts-dir DIR] [--outdir DIR]
```

Reads `selexprep_manifest.json` + `round_*/counts.parquet` (from the manifest's
folder unless `--counts-dir` is given); writes four PNGs and a depth-aware
`flags.yaml` to `qc/` next to the manifest unless `--outdir` is given (files
listed in [Output layout](api.md#output-layout)). It warns on stderr for each round that was extracted but has no
`counts.parquet`, with the `count` command to run. The flags are explained in
[QC flags](own-reads.md#qc-flags).

## `run` — batch driver

```bash
selexprep run accessions.tsv --outdir OUT [--resume] [--stop-on-error] [--backend ena|auto|kingfisher|sra] [--allow-manual-review] [--timeout-s 30]
```

Runs the full chain per accession (TSV with an `accession` column), emitting
`OUT/<accession>/…` plus a corpus-level `run_summary.tsv`, and prints one
progress line per accession and stage on stderr. `--resume` skips completed
accessions; by default per-accession failures are recorded in
`run_summary.tsv` and the batch goes on; `--stop-on-error` halts at the first
one and exits 1. `--backend`, `--allow-manual-review` and `--timeout-s` are
passed to `fetch` (see `fetch` above, and
[when fetch refuses](#when-fetch-refuses-no-round-number-in-the-metadata)).
`run` takes no primer options: to continue an accession that `detect` could
not infer, run `extract` with `--override-primer-*` by hand. See the
[batch tutorial](batch.md).

## `catalog` — browse the bundled discovery catalog

```bash
selexprep catalog list [--target TEXT] [--organism TEXT] [--source TEXT] [--min-rounds N] [--insdc-only] [--limit 50]
selexprep catalog show <ACCESSION>
selexprep catalog version
selexprep catalog refresh [--out FILE.csv] [--preserve-enrichment | --no-preserve-enrichment]
```

The catalog lists public SELEX deposits that were found by searching ENA or
figshare/Zenodo. It ships with the package; `list`, `show` and `version` work
offline.

- `catalog list` prints the first `--limit` matching rows, then `Matched: N`
  and the catalog version. The filters are case-insensitive substring matches
  and can be combined: `--target` on `protein_target`, `--organism` on
  `target_organism`, `--source` on `source`. `--min-rounds N` keeps rows whose
  `n_rounds_declared` is at least `N`, and drops rows without a value.
  `--insdc-only` keeps the INSDC accessions, the ones `fetch` and `run` can
  download.
- `catalog show ACC` prints every non-empty column of one row and whether it is
  fetchable. `ACC` must be written as in `bioproject_id`.
- `catalog version` prints the snapshot id of the shipped catalog.
- `catalog refresh` re-runs the ENA searches (it needs network access and takes
  about a minute) and rewrites the catalog CSV **inside your installed
  package**, with `bioprojects_excluded.csv` next to it. `list` and `show` then
  read the new file, while `catalog version` keeps printing the shipped
  snapshot id. To undo it, reinstall the package (with pip:
  `python -m pip install --force-reinstall --no-deps selexprep==<version>`).
  `--out FILE.csv` writes a separate copy instead; `list` and `show` do not
  read it, so open it with pandas or a spreadsheet. By default the
  hand-entered columns (`protein_target`, `paper_doi`, `paper_pmid`,
  `n_rounds_declared`) and the figshare/Zenodo rows are carried over from the
  current catalog; `--no-preserve-enrichment` drops both. `refresh` does not
  change the curated metadata layer.

### Catalog columns

| Column | What it holds |
|---|---|
| `bioproject_id` | INSDC study accession (`PRJNA…`, `PRJEB…`, `PRJDB…`, `SRP`/`ERP`/`DRP…`), or `figshare:<id>` / `zenodo:<id>` for a deposit outside INSDC. |
| `source` | Where the row was found: `ena` for INSDC rows, `figshare:<id>` or `zenodo:<id>` otherwise. |
| `study_title` | Study title from ENA or the deposit. |
| `protein_target` | Selection target, entered by hand. Filled for very few rows. |
| `target_organism` | ENA's organism field for the samples. Often `synthetic construct`, otherwise usually the organism of the cells used. It is not the selection target. |
| `paper_doi`, `paper_pmid` | Publication, entered by hand. Filled for very few INSDC rows; `paper_doi` is filled for most figshare/Zenodo rows. |
| `n_rounds_declared` | Number of rounds, entered by hand. Filled for very few rows. |
| `abstract` | Study abstract; can be empty. |
| `fetchable` | Printed by `list` and `show`: `yes` for INSDC rows, `discovery-only` for figshare/Zenodo rows, which `fetch` and `run` cannot download. |

`--target` and `--min-rounds` search hand-entered columns that are sparse, so a
miss is not proof that no deposit exists. Every deposit's curated target,
chemistry, random-region length and number of rounds are in the
[curated catalog metadata](api.md#curated-catalog-metadata).
`fetchable: yes` means only that the reads are in INSDC: `fetch --dry-run`
shows whether any run gets a round number.

## Exit codes and output streams

Summaries go to stdout; warnings, progress lines and errors go to stderr.

| Exit code | Meaning |
|---|---|
| 0 | The stage finished. |
| 1 | A runtime failure: ENA could not be reached, or its service kept failing (`inspect`, `fetch`), some downloads of `fetch` failed, `catalog show` did not find the accession, or `run --stop-on-error` stopped at a failed accession. |
| 2 | Bad arguments or input refused before any work: a missing input file, a malformed round map or sample sheet, a truncated or corrupt gzip FASTQ, an accession ENA does not know, `fetch` refusing an accession with no round numbers, `extract` refusing an `UNABLE_TO_INFER` report, cutadapt stopping on an input (for example R1 and R2 files that are not properly paired), or `extract` finding an earlier extraction in `--outdir` without `--rebuild`. |

Exit code 0 does not mean the data are usable:

- `detect` exits 0 when it returns `UNABLE_TO_INFER`: read `status` from
  `library_report.json`.
- `detect` also exits 0, with `UNABLE_TO_INFER` (fewer than 500 reads),
  when a file is not FASTQ at all.
- `extract` exits 0 when it kept few or no reads. It warns on stderr when an
  input kept under half of its reads, or under half the yield of the best
  input (`<file>: kept X of Y reads`); compare
  `n_out` with `n_in` in `OUT/trim_reports.json`, or look at
  `OUT/qc/read_retention.png`.
- `qc` exits 0 whatever flags it raises: read `qc/flags.yaml`.
- `run` exits 0 once `run_summary.tsv` is written, even if some accessions
  failed: check its `status` column, or pass `--stop-on-error`.
