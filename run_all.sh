#!/usr/bin/env bash
# Runs the whole analysis, from the repository root.
set -euo pipefail
cd "$(dirname "$0")"

steps=(
  01_prepare_data
  02_run_selection
  03_stability_consensus
  04_classification
  05_table1_cohort
  06_signature_taxonomy
  07_pathway_enrichment
)

for step in "${steps[@]}"; do
  echo "=== ${step} ==="
  Rscript "scripts/${step}.R"
done
