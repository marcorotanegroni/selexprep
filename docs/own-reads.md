# Your own reads

`detect` infers the primers from the reads alone, so check what it called
before you count anything. This page gives the commands for FASTQ files already
on disk, what to check, and the situations that come up on real runs.

## The basic recipe

`run` is for accessions; for local files, drive the stages yourself. The round
map is a tab-separated file with the header `file<TAB>round_number` and one
line per FASTQ; files are matched by file name only, so names must be unique
([details](cli.md#round-map)). Files that share a `round_number` are pooled
into one `round_NN/`. Use your own file names and one line per round; the
round number is your own label, and the earliest round is the one `detect`
infers from. You can also write the file in a text editor, or save it from
Excel as tab-delimited text.

```bash
printf 'file\tround_number\nround_00.fastq.gz\t0\nround_01.fastq.gz\t1\nround_02.fastq.gz\t2\n' > rounds.tsv

selexprep detect round_00.fastq.gz round_01.fastq.gz round_02.fastq.gz \
    --round-map rounds.tsv --outdir ./out

# Stop and read what detect printed (see "Check what detect called" below).
# If it does not match your design, give extract your own primers.

selexprep extract round_00.fastq.gz round_01.fastq.gz round_02.fastq.gz \
    --library-report ./out/library_report.json --round-map rounds.tsv --outdir ./out

for f in ./out/round_[0-9]*/*extracted.fasta.gz; do
    [ -e "$f" ] || continue
    d=$(dirname "$f"); selexprep count "$f" --round "${d##*round_}" --outdir ./out
done

selexprep qc ./out/selexprep_manifest.json
```

## Check what `detect` called

`detect` prints the `status`, the `extraction_mode`, the called `primer_5p` and
`primer_3p`, the most common random-region length (printed as
`random region`, `n_length_mode` in the report) and the orientation; all of
them are also in `out/library_report.json`. They should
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
alone: a random-region length longer than your design, or a `primer_3p` that
is not your 3' constant, means you should give your own primers:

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

- `extract` warns when a supplied primer is in under 5% of the reads, and says
  so if its reverse complement is there instead.
- A primer override replaces a primer but keeps the report's `extraction_mode`.
  If `detect` reported a one-sided mode, `extract` would still trim one side
  only (it warns): `--extraction-mode BOTH_PRIMERS_SINGLE_READ` makes it trim
  both. The other values are `FIVE_PRIME_ONLY`, `THREE_PRIME_ONLY` and
  `PAIRED_END_SPLIT_PRIMERS`.

If you have not run `extract` yet, `--rebuild` just writes to `./out`, and the
`count` loop and `qc` of [the basic recipe](#the-basic-recipe) work as
written. Over an earlier extraction, `--rebuild` only overwrites files with the
same names: delete any `round_NN/partial_*extracted*.fasta.gz` the first
extraction left, then run the `count` loop and `qc` again (the old
`counts.parquet` and `qc/` are not replaced either).

To keep the first extraction, leave out `--rebuild`: the outputs then go to
`./out/overridden/`. Count and QC them there, and delete `./out/overridden`
before retrying with other primers:

```bash
for f in ./out/overridden/round_[0-9]*/*extracted.fasta.gz; do
    [ -e "$f" ] || continue
    d=$(dirname "$f"); selexprep count "$f" --round "${d##*round_}" --outdir ./out/overridden
done
selexprep qc ./out/overridden/selexprep_manifest.json
```

## Reads in both orientations

Ligation-based preps sequence each molecule from either end. With
`orientation: MIXED` (between 5% and 95% of the reads reversed), `extract`
keeps the reads in the forward orientation and drops the others:
`strand_report.tsv` counts both, and `qc` raises `strand_mix` only when more
than 20% of a round's reads are reversed. When about 30% or more of the reads
are reversed, `detect` can return `UNABLE_TO_INFER` even when the earliest
round is given. To keep both orientations, trim with cutadapt directly and
count the result, once per round:

```bash
cutadapt --revcomp -g "ATCCAGAGTGACGCAGCATTGC...TGGACACGGTGGCTTAGTCAA" \
    --discard-untrimmed -o both_round_00.fastq.gz round_00.fastq.gz
selexprep count both_round_00.fastq.gz --from-pretrimmed-fastq --round 0 --outdir ./out_both
```

`count` writes no manifest, so `qc` cannot run on these counts alone.
`selexprep qc ./out/selexprep_manifest.json --counts-dir ./out_both --outdir ./out_both/qc`
covers their counts-based flags and plots; read retention, primer match and
`strand_mix` still describe the forward-only extraction in `./out`.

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
  on these files but still counts them, so do not pass them to it.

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

With one round, **the status is capped at `MEDIUM`**, because the cross-round
signals need two or more rounds. Check the called primers against your design,
or pass yours with `--override-primer-5p/3p`. The status stays `MEDIUM`.

## When `detect` returns `UNABLE_TO_INFER`

By design, `extract` then **refuses rather than guessing**. If every read is
about as long as your random region, the reads are already trimmed: skip
`extract` and run `count FILE --from-pretrimmed-fastq --round N` for each
round. Otherwise supply your constants explicitly, from your design or the
publication (`selexprep catalog show ACC` prints `paper_doi` when known):

```bash
# your 5' constant as is; your 3' constant as it reads in the FASTQ
# (the reverse primer as ordered, reverse-complemented)
selexprep extract round_*.fastq.gz \
    --library-report ./out/library_report.json --round-map rounds.tsv \
    --override-primer-5p GGTAATACGACTCACTATAGGG \
    --override-primer-3p CCATGCATGCATGCATGCAT \
    --rebuild --outdir ./out
```

If `./out` already held an extraction, this also writes `extract_diff.tsv`,
which compares it with the new one round by round. Then run `count` for every
round, then `qc` ([what `--rebuild` replaces](#reads-longer-than-the-construct)).

For an accession that `run` left at `EXTRACT_REFUSED`, see
[Continuing an accession by hand](batch.md#continuing-an-accession-by-hand).

## QC flags

`qc/flags.yaml` lists what `qc` found suspicious:

| Flag | Raised when |
|---|---|
| `low_total_reads` | a round has fewer than 10,000 reads |
| `low_primer_match` | `match_rate_5p` or `match_rate_3p` (earliest round) is below 0.4 |
| `adapter_contamination_high` | a known sequencing adapter is in more than 5% of the earliest round's raw reads. Expected when the reads run past the construct; a full-insert `extracted.fasta.gz` is unaffected. Check `primer_3p` and `n_length_mode` ([Reads longer than the construct](#reads-longer-than-the-construct)) |
| `strand_mix` | more than 20% of a round's reads are in the reverse orientation |
| `n_length_variation_across_rounds` | the rounds have more than two different most-common random-region lengths |
| `unexpected_rarefied_diversity_increase` | diversity at equal depth goes up in a later round |
| `requires_read_merging_for_full_insert` | the primers are split between R1 and R2 |

Each flag in `flags.yaml` has a `severity`: `warn` (look at the data) or
`info` (expected in some designs).

## Feeding downstream tools

To follow sequences across rounds, use the enrichment script in the
[README](https://github.com/marcorotanegroni/selexprep#after-counting). Most
other tools take a plain table or FASTA. This writes one round's counts as a
TSV (for a spreadsheet or R) and its 500 most abundant sequences as FASTA.
After `run`, the files are under `out/<ACCESSION>/`; after an override without
`--rebuild`, under `out/overridden/`.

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
- **RaptGen**: decompress first (it reads only `.fasta`, `.fa` or `.fastq`) and
  pass empty adapters (`--fwd '' --rev ''`); left unset, it can take
  random-region bases for an adapter (from RaptGen's source; not tested on
  selexprep output).
- **AptaSUITE** trims raw reads itself: give it the raw FASTQs and `primer_5p`
  / `primer_3p` from `library_report.json`; check its documentation for the
  orientation it expects for `primer_3p`.
- **R**: read `counts.parquet` with `arrow::read_parquet()`. The
  [API reference](api.md#countsparquet) describes its columns.
