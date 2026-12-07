# Roadmap

Not yet implemented:

- **AnnData output** — `.h5ad` export for ML-pipeline consumers
- **BibTeX auto-citation** — BioProject → PubMed E-utils → `citations.bib`
- **HTML report per dataset** — single self-contained `report.html` with all QC plots + flags + LibraryReport
- **Library-type classification** — metadata-driven DNA/RNA hint surface
- **Optional read merging** — bbmerge / vsearch / pear / flash subprocess wrappers; completes the `PAIRED_END_SPLIT_PRIMERS` path with joined counts
- **Corpus-level analytics** — cross-dataset queries, primer-reuse detection, last-round-uniques histogram with statistical summaries
- **Barcode inference** — automatic barcode discovery when no sample sheet is provided
- **figshare/Zenodo downloads** — `fetch` for the 113 discovery-only catalog rows
- **User-supplied catalogs** — `catalog` on your own deposit list
