# selexprep

**Accession-first preprocessing for public HT-SELEX datasets with primer auto-inference.**

> `selexprep` is not another aptamer-analysis suite. It is the missing accession-to-clean-library preprocessing layer, with primer inference, uncertainty reporting, random-region extraction, and reproducible outputs.

> **Install:** `pip install selexprep` (Python 3.10 or newer), or
> `mamba install -c conda-forge -c bioconda selexprep`. Source and issues on
> [GitHub](https://github.com/marcorotanegroni/selexprep).

## Sections

- [Quick start](quickstart.md) — single accession, start to finish
- [Your own reads](own-reads.md) — what to check after `detect`, adapter read-through, orientation, paired-end, downstream tools
- [Batches and workflow managers](batch.md) — many accessions with `run`; Snakemake and Nextflow
- [LibraryReport reference](library-report.md) — every field of the inference output explained
- [CLI reference](cli.md) — all eight `selexprep` subcommands
- [API reference](api.md) — reading the outputs from Python; manifest fields and `counts.parquet` columns
- [Examples](examples.md) — runnable notebooks (toy + cached-real)
- [Limitations](limitations.md) — what `selexprep` does not do; known constraints
- [Roadmap](roadmap.md) — features not yet implemented (read merging, AnnData, HTML report, …)

## Citing

Cite the archived release of selexprep you ran:
[doi:10.5281/zenodo.21240947](https://doi.org/10.5281/zenodo.21240947) resolves
to the latest version and lists the DOI of every release. Citation metadata is
in [`CITATION.cff`](https://github.com/marcorotanegroni/selexprep/blob/main/CITATION.cff).

When you reanalyse a public deposit, also cite the original study: its
accession (recorded as `accession`, `bioproject_id` and `runs` in
`selexprep_manifest.json` when you used `run`) and the associated publication.
`selexprep catalog show <ACC>` prints `paper_doi` when the catalog has it, which
is rare for INSDC deposits; otherwise look up the study on its ENA or NCBI
BioProject page.
