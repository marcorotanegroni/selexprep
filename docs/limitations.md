# Limitations

This page lists what `selexprep` does not currently do; the
[Roadmap](roadmap.md) lists what is planned.

- **Read merging.** `PAIRED_END_SPLIT_PRIMERS` rounds (the primers on different mates) are written as separate R1 and R2 half-inserts, and `run` does not count them. Do not count the `partial_*_extracted_R1` / `_R2` files yourself. To get full inserts, merge overlapping pairs first (vsearch, bbmerge, fastp or NGmerge) and run `selexprep` on the merged reads as single-end; see [Paired-end reads](own-reads.md#paired-end-reads).
- **Inferring degenerate primers.** `detect` infers constants over A, C, G and T. A primer with IUPAC codes can be supplied with `--override-primer-*`: cutadapt matches its codes, while the match rate in the manifest counts each code as a mismatch.
- **Barcode inference.** Demultiplexing needs a sample sheet that lists the barcodes (see [Multiplexed FASTQ](cli.md#multiplexed-fastq)).
- **DNA vs RNA classification from FASTQ.** RNA SELEX is sequenced as cDNA, so reads are A/C/G/T regardless. Assay type is read from SRA metadata when available; classification from FASTQ is not currently implemented.
- **Clustering, motif discovery, structure motif scoring, binding-affinity prediction.** Left to the tools that read `selexprep` outputs (FASTAptameR, MEME, RaptGen, APTANI2 and others). APTANI2 reads the raw FASTQ of one round, not the extracted FASTA, with `primer_5p`, `primer_3p` and the read length as parameters.
- **Parquet bit-identical reproducibility across `pyarrow` versions.** Only FASTA/TSV/JSON outputs are byte-deterministic. `counts.parquet` is not hashed in the manifest, because Parquet bytes can change between `pyarrow` versions; the manifest records `pyarrow_version` instead.
- **Primer calls that differ from the publication.** A partial or mismatched primer call often reflects the deposit, not a tool error: the reads can run through into adapter or cloning sequence, or carry several co-dominant constants. Compare the call with the publication and pass `--override-primer-*` if needed. The recovery numbers are in the [Tier 1 scorecard](https://github.com/marcorotanegroni/selexprep/blob/main/benchmarks/README.md#tier-1--primer-recovery-scorecard).

## Known problem deposits

**PRJNA321551 (CCR7), about 22 GB.** Runs SRR3510043–SRR3510053 (library names
`aptasim_roundN`) are AptaSim-simulated reads, not HeLa cell-SELEX. They share
the BioSample of the real runs, so `fetch` puts both in the same rounds. Do not
use `run` on this accession. After `fetch`, run `detect` and `extract` on the
FASTQs of SRR3510035–SRR3510042 only, with a round map that lists only those
files.
