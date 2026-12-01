# Limitations

These are the documented boundaries of the current version — the operating
envelope you can check your dataset against. They are **not** a commitment that
every item will be implemented: some are deliberate scope boundaries (handled by
downstream tools), others are possible future directions. The following are not
supported:

- **Read merging.** In `PAIRED_END_SPLIT_PRIMERS` mode (the primers on different mates), `extract` writes the trimmed R1 and R2 sides separately and `run` skips `count` and `qc` for those rounds. By hand, `count` warns on a `partial_*` input but still counts it, so do not pass it the `partial_*_extracted_R1`/`_R2` files: each holds part of the insert. To get full inserts now, merge each pair yourself when R1 and R2 overlap (2 × read length longer than 5' constant + random region + 3' constant), for example `vsearch --fastq_mergepairs r0_R1.fastq.gz --reverse r0_R2.fastq.gz --fastqout r0.fastq` (bbmerge, fastp or NGmerge also work). Merge the raw reads, not the `partial_*` outputs, then run `detect`, `extract` and `count` on the merged files as single-end: a round map that lists only them, and no `--paired-r2`. Pairs that do not overlap cannot be merged.
- **Inferring degenerate primers.** `detect` infers constants over A, C, G and T. A primer with IUPAC codes can be supplied with `--override-primer-*`: cutadapt matches its codes, while the match rate in the manifest counts each code as a mismatch.
- **Barcode inference.** Demultiplexing needs a sample sheet that lists the barcodes (see [Multiplexed FASTQ](cli.md#multiplexed-fastq)).
- **DNA vs RNA classification from FASTQ.** RNA SELEX is sequenced as cDNA, so reads are A/C/G/T regardless. Assay type is read from SRA metadata when available; classification from FASTQ is not currently implemented.
- **Clustering, motif discovery, sequence–structure motif scoring, binding-affinity prediction.** Handled by FASTAptameR, MEME / RaptGen-UI, APTANI2, RaptGen / DeepSELEX / AptaTrans respectively — `selexprep` outputs feed into these. APTANI2 reads the raw FASTQ of one round rather than the extracted FASTA, with the flanking constants and read length that `detect` reports as parameters.
- **Parquet bit-identical reproducibility across `pyarrow` versions.** Only FASTA/TSV/JSON outputs are byte-deterministic. `counts.parquet` is not hashed in the manifest, because Parquet bytes can change between `pyarrow` versions; the manifest records `pyarrow_version` instead. `count` and `qc` do not update the manifest.

## Benchmark (Tier 1 scorecard) — how to read the recovery numbers

The primer-recovery benchmark scores recovery of the **paper-reported** primer from **real deposited reads**. Caveats for interpreting it:

- **Small, non-random set.** The recovery arm is a hand-curated set of deposits whose library is paper-documented (7 deposits), not a random sample. Report exact / partial / miss counts separately — never a single headline rate or an "X/N" that implies a representative sample.
- **Limited lab independence.** Some rows share a lab or library family (e.g. the two RaptRanker RNA deposits), so the number of *independent* constructs is smaller than the row count.
- **Reads can differ from the paper template.** Deposited reads sometimes carry an extended or heterogeneous constant region — read-through into adapter/cloning sequence, or several co-dominant variants — that does not equal the clean paper primer. `detect` reports what is physically in the reads (surfacing `MEDIUM` / partial / mismatch) rather than fabricating the paper sequence, so a "partial" or "mismatch" often describes the **deposit**, not a tool error.
- **Read-resolved truths are not scored as paper recovery.** Where the only available truth for one side was derived from the deposited reads themselves, that side is flagged (`score_3p = false`) and excluded from the paper-grounded tally — scoring an inferred call against a read-derived truth would be circular. The pair is scored on the independent (paper-grounded) side alone.
- **Specificity / refusal arms are the complement.** On pre-trimmed (N-region-only) and adapter-colliding deposits the correct behavior is **no primer call**; those arms report false-positive calls against a target of 0, not recovery.
