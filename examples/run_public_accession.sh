#!/usr/bin/env bash
# Run selexprep end-to-end on one public SELEX accession.
# Fetches FASTQs from ENA, so it needs network access. PRJNA615076 is 11
# paired-end rounds, about 300 MB, so expect several minutes; `run` prints its
# summary when it finishes. To preview the runs and file sizes first, with no
# download:  selexprep inspect PRJNA615076
# Usage:  bash examples/run_public_accession.sh
set -euo pipefail

demo="$(dirname "$0")/demo_public"
mkdir -p "$demo"
printf 'accession\nPRJNA615076\n' >"$demo/accessions.tsv"

selexprep run "$demo/accessions.tsv" --outdir "$demo/out" --resume --stop-on-error

echo
echo "Done. Key outputs to look at:"
echo "  $demo/out/PRJNA615076/library_report.json     # inferred primers + status"
echo "  $demo/out/PRJNA615076/round_*/counts.parquet  # per-round unique-sequence counts"
echo "  $demo/out/PRJNA615076/qc/flags.yaml           # depth-aware QC flags"
echo "  $demo/out/run_summary.tsv                     # corpus-level summary"
