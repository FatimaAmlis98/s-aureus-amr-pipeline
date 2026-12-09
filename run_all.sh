#!/usr/bin/env bash
set -euo pipefail

# Usage:
#   bash run_all.sh          # Runs active config/config.yaml (test set by default)
#   bash run_all.sh main     # Runs main accession list (config/accessions_main.tsv)
#   bash run_all.sh test     # Runs 4-genome test set (config/accessions_test.tsv)

MODE="${1:-default}"
CORES="${CORES:-4}"
DB_PARENT="data/amrfinder_db"

if ! command -v amrfinder >/dev/null 2>&1; then
  echo "ERROR: 'amrfinder' not found on PATH. Activate the conda env first:" >&2
  echo "  conda activate s-aureus-amr" >&2
  exit 1
fi

if [ ! -d "${DB_PARENT}/latest" ]; then
  echo "AMRFinderPlus database not found at ${DB_PARENT}/latest. Downloading now..."
  mkdir -p "${DB_PARENT}"
  amrfinder_update -d "${DB_PARENT}"
fi

CONFIG_OVERRIDE=""
RESULTS_DIR="results"
if [ "${MODE}" = "test" ]; then
  # Test runs write to a separate directory so that verifying the controls cannot
  # overwrite the committed results and figures from a main run.
  RESULTS_DIR="results_test"
  CONFIG_OVERRIDE="--config accessions_file=config/accessions_test.tsv results_dir=${RESULTS_DIR}"
elif [ "${MODE}" = "main" ]; then
  if [ ! -f "config/accessions_main.tsv" ]; then
    echo "config/accessions_main.tsv not found. Selecting 80 reproducible RefSeq assemblies (seed=42)..."
    python scripts/select_accessions.py --n 80 --seed 42 --max-per-bioproject 2 --out config/accessions_main.tsv
  fi
  CONFIG_OVERRIDE="--config accessions_file=config/accessions_main.tsv"
fi

echo "Running Snakemake workflow (${MODE}) with ${CORES} cores..."
snakemake --snakefile workflow/Snakefile --cores "${CORES}" ${CONFIG_OVERRIDE}

echo "Summarising acquired genes versus point mutations..."
python scripts/determinant_classes.py \
  --long "${RESULTS_DIR}/amr_long.tsv" \
  --matrix "${RESULTS_DIR}/amr_matrix.tsv" \
  --out "${RESULTS_DIR}/determinant_class_summary.tsv"

if [ "${MODE}" = "test" ]; then
  echo "Checking control genomes against their known mecA status..."
  python scripts/check_controls.py \
    --expected config/accessions_test.tsv \
    --matrix "${RESULTS_DIR}/amr_matrix.tsv"
fi

echo "Running unit tests..."
pytest -q tests/

echo "Done. Key outputs written to ${RESULTS_DIR}/."
