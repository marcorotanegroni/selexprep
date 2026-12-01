# Your own reads

`detect` infers the primers from the reads alone, so check what it called
before you count anything. This page covers what to check and the situations
that come up on real runs. The basic recipe for local FASTQ files is in the
[README](https://github.com/marcorotanegroni/selexprep#i-only-have-my-own-local-fastqs).

## Check what `detect` called

`detect` prints the `status`, the `extraction_mode`, the called `primer_5p` and
`primer_3p`, the most common random-region length (`n_length_mode`) and the
orientation; all of them are also in `out/library_report.json`. They should
match your library design. `primer_3p` is the 3' constant as it reads in the
FASTQ, that is your reverse primer as ordered, reverse-complemented.

| `status` | What it means | What to do |
|---|---|---|
| `HIGH` | the reads strongly support the call (`confidence` ≥ 0.85) | it is still not a verified boundary: check the primers and length against your design |
| `MEDIUM` | weaker support (0.60–0.85), or only one round was given | compare with your design; if they differ, give your primers to `extract` (below) |
| `LOW` | weak support (0.30–0.60) | `extract` still runs, so give your primers rather than rely on the call |
| `UNABLE_TO_INFER` | no usable call | `extract` refuses until you give the primers ([below](#when-detect-returns-unable_to_infer)) |

The [LibraryReport reference](library-report.md) explains every field.

## Reads longer than the construct

If the read length exceeds 5' constant + random region + 3' constant, the reads
run into the sequencing adapter. `detect` can then call the adapter as the 3'
primer, or report a one-sided `extraction_mode` (`FIVE_PRIME_ONLY`,
`THREE_PRIME_ONLY`), whose `partial_*_extracted.fasta.gz` output keeps the
other constant and the adapter. `detect` warns when a called primer contains
adapter sequence or when the mode is one-sided, but do not rely on the warning
alone: an `n_length_mode` longer than your random region, or a `primer_3p` that
is not your 3' constant, means you should give your own primers:

```bash
# replace both sequences with your own 5' and 3' constants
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
  round, then `qc`. If `./out` holds no extraction yet, `--rebuild` replaces
  nothing and writes straight to `./out`. To retry an override with other
  primers, delete `./out/overridden` first.

## Reads in both orientations

Ligation-based preps sequence each molecule from either end. With
`orientation: MIXED` (between 5% and 95% of the reads reversed), `extract`
keeps the reads in the forward orientation and drops the others:
`strand_report.tsv` counts both, and `qc` raises `strand_mix` only when more
than 20% of a round's reads are reversed. When about 30% or more of the reads
are reversed, `detect` can return `UNABLE_TO_INFER` even when the earliest
round is given. To keep both orientations, trim with cutadapt directly and
count the result:

```bash
cutadapt --revcomp -g "ATCCAGAGTGACGCAGCATTGC...TGGACACGGTGGCTTAGTCAA" \
    --discard-untrimmed -o both_round_00.fastq.gz round_00.fastq.gz
selexprep count both_round_00.fastq.gz --from-pretrimmed-fastq --round 0 --outdir ./out_both
```

## QC flags

`qc/flags.yaml` lists what `qc` found suspicious:

| Flag | Raised when |
|---|---|
| `low_total_reads` | a round has fewer than 10,000 reads |
| `low_primer_match` | `match_rate_5p` or `match_rate_3p` (earliest round) is below 0.4 |
| `adapter_contamination_high` | a known sequencing adapter is in more than 5% of the earliest round's raw reads. Expected when the reads run past the construct: a full-insert extraction (`extracted.fasta.gz`) drops everything after the 3' constant, so check `primer_3p` and `n_length_mode` rather than the extracted data |
| `strand_mix` | more than 20% of a round's reads are in the reverse orientation |
| `n_length_variation_across_rounds` | the rounds have more than two different most-common random-region lengths |
| `unexpected_rarefied_diversity_increase` | diversity at equal depth goes up in a later round |
| `extraction_mode_changed_across_rounds` | reserved: not raised yet (`qc` reads one manifest) |
| `requires_read_merging_for_full_insert` | the primers are split between R1 and R2 |

Each flag in `flags.yaml` has a `severity`: `warn` (look at the data) or
`info` (expected in some designs).

## Feeding downstream tools

To follow sequences across rounds, use the enrichment script in the
[README](https://github.com/marcorotanegroni/selexprep#after-counting). Most
other tools take a plain table or FASTA. This writes one round's counts as a
TSV (for a spreadsheet or R) and its 500 most abundant sequences as FASTA
(after `run`, the files are under `out/<ACCESSION>/`):

```python
import pandas as pd

counts = pd.read_parquet("out/round_02/counts.parquet").sort_values("rank")
counts.to_csv("round_02_counts.tsv", sep="\t", index=False)
with open("round_02_top500.fasta", "w") as fh:
    for row in counts.head(500).itertuples():
        fh.write(f">rank{row.rank}_reads{row.reads}\n{row.sequence}\n")
```

- **FASTAptameR**: decompress a round's reads
  (`gunzip -c out/round_02/extracted.fasta.gz > round_02.fasta`) and load
  `round_02.fasta` into FASTAptameR-Count.
- **MEME** and other motif finders: the top-N FASTA above.
- **RaptGen** reads only uncompressed `.fasta`, `.fa` or `.fastq` files, so
  decompress first. The reads are already trimmed, so pass empty adapters
  (`--fwd '' --rev ''`); left unset, RaptGen estimates adapters from the read
  ends and can take random-region bases for an adapter. (This is from RaptGen's
  source code; we have not run RaptGen on selexprep output.)
- **AptaSUITE** trims raw reads itself: give it the raw FASTQs and `primer_5p`
  / `primer_3p` from `library_report.json`. `primer_3p` is written as it reads
  in the FASTQ; we have not checked which orientation AptaSUITE expects, so
  check its documentation before you enter it.
- **R**: read `counts.parquet` with `arrow::read_parquet()`. The
  [API reference](api.md#countsparquet) describes its columns.

## Paired-end reads

The README gives the
[paired-end recipe](https://github.com/marcorotanegroni/selexprep#my-reads-are-paired-end-r1--r2).
What `extract` does with the two mates depends on where the constants are:

- If R1 alone spans both constants (`extraction_mode: BOTH_PRIMERS_SINGLE_READ`),
  `extract` trims R1 only: R2 is listed and hashed in the manifest but not
  used.
- If the 5' constant sits on R1 and the 3' on R2, `detect` reports
  `extraction_mode: PAIRED_END_SPLIT_PRIMERS` and `extract` writes the two
  trimmed sides separately (`partial_5p_extracted_R1…` +
  `partial_3p_extracted_R2…`). These are half-inserts: stitching the sides
  into one full-length insert is **read merging, not yet implemented**. `run`
  therefore skips `count`/`qc` for split-primer rounds. By hand, `count` warns
  on these files but still counts them, so do not pass them to it. In this
  mode `primer_3p` is still given in the forward orientation, as it reads
  after the random region; in the R2 FASTQ it appears reverse-complemented at
  the start of the read.

To get full inserts now, merge each pair yourself before selexprep. This needs
R1 and R2 to overlap: twice the read length must exceed 5' constant + random
region + 3' constant by at least 10 nt (vsearch's default minimum overlap,
`--fastq_minovlen`). For example, with vsearch:

```bash
vsearch --fastq_mergepairs r0_R1.fastq.gz --reverse r0_R2.fastq.gz --fastqout r0.fastq
```

Then run `detect`, `extract` and `count` on the merged files as single-end
reads: a round map that lists only the merged files, and no `--paired-r2`.
Merge the raw reads, not the `partial_*` outputs (they are FASTA, without
qualities).

## A single round

With one round, **the status is capped at `MEDIUM`** (the numeric
`confidence` is not lowered), because cross-round persistence (the strongest
SELEX-specific primer signal) needs ≥2 rounds. `detect` warns and falls back to
within-round signals (primer match rate, flank position, low-entropy region,
adapter blacklist). Verify the inferred primers before trusting extraction —
or, if you designed the library and know the primers, pass them with
`--override-primer-5p/3p` and extraction uses yours. The status stays
`MEDIUM`. An override does not change `library_report.json`; the copy of the
report in `selexprep_manifest.json` keeps its status, except that
`UNABLE_TO_INFER` becomes `MEDIUM`. Your primers are recorded under
`parameters` in the manifest.

## When `detect` returns `UNABLE_TO_INFER`

By design, `extract` then **refuses rather than guessing**. If every read is
about as long as your random region, the reads are already trimmed: skip
`extract` and run `count FILE --from-pretrimmed-fastq --round N` for each
round. Otherwise supply your constants explicitly, from your design or the
publication (`selexprep catalog show ACC` prints `paper_doi` when known):

```bash
# replace both sequences with your own 5' and 3' constants
selexprep extract round_*.fastq.gz \
    --library-report ./out/library_report.json --round-map rounds.tsv \
    --override-primer-5p GGTAATACGACTCACTATAGGG \
    --override-primer-3p CCATGCATGCATGCATGCAT \
    --rebuild --outdir ./out
```

With `--rebuild` the outputs go to `./out`; without it, to `./out/overridden/`,
so an earlier extraction is kept. If `./out` already holds an extraction,
`--rebuild` also writes `extract_diff.tsv` comparing it with the new one, round
by round. Then run `count` for every round and `qc` on the new extraction:
`--rebuild` does not replace counts or QC from an earlier extraction. You can
also edit `library_report.json` by hand and re-run without overrides.

For an accession that `run` left at `EXTRACT_REFUSED`, see
[Continuing an accession by hand](batch.md#continuing-an-accession-by-hand).
