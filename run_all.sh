#!/usr/bin/env bash
set -euo pipefail

# Usage:
#   bash run_all.sh          # Refuses: a mode is required
#   bash run_all.sh main     # Runs main accession list (config/accessions_main.tsv)
#   bash run_all.sh test     # Runs 4-genome test set (config/accessions_test.tsv)

MODE="${1:-}"
case "${MODE}" in
  main|test) ;;
  *)
    echo "Usage: bash run_all.sh [main|test]" >&2
    echo "Refusing to run without an explicit mode. An unqualified run would send" >&2
    echo "whichever accession list config/config.yaml points at into results/, which" >&2
    echo "can overwrite the committed cohort output with the 4 control genomes." >&2
    exit 2
    ;;
esac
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
    echo "ERROR: config/accessions_main.tsv is missing." >&2
    echo "Refusing to draw a replacement cohort automatically: NCBI grows continuously," >&2
    echo "so a fresh draw would produce a different 80 genomes and results that no longer" >&2
    echo "match the numbers and figures committed here. To draw a comparable cohort:" >&2
    echo "  python scripts/select_accessions.py --n 80 --seed 42 --max-per-bioproject 2 \\" >&2
    echo "    --released-before 2026-12-09 --out config/accessions_main.tsv" >&2
    exit 3
  fi
  CONFIG_OVERRIDE="--config accessions_file=config/accessions_main.tsv"
fi

echo "Running Snakemake workflow (${MODE}) with ${CORES} cores..."
snakemake --snakefile workflow/Snakefile --cores "${CORES}" ${CONFIG_OVERRIDE}

# Record what actually produced these calls. The database release changes the calls,
# so pinning the software alone does not pin the result.
mkdir -p "${RESULTS_DIR}"
{
  echo "run_mode: ${MODE}"
  echo "run_date_utc: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo "amrfinder_db_version: $(basename "$(readlink -f "${DB_PARENT}/latest" 2>/dev/null || echo unknown)")"
  echo "amrfinder_version: $(amrfinder --version 2>/dev/null || echo unknown)"
} > "${RESULTS_DIR}/run_provenance.txt"
echo "Wrote ${RESULTS_DIR}/run_provenance.txt"

echo "Summarising acquired genes versus point mutations..."
python scripts/determinant_classes.py \
  --long "${RESULTS_DIR}/amr_long.tsv" \
  --matrix "${RESULTS_DIR}/amr_matrix.tsv" \
  --out "${RESULTS_DIR}/determinant_class_summary.tsv"

python scripts/mec_complex_classes.py \
  --long "${RESULTS_DIR}/amr_long.tsv" \
  --out "${RESULTS_DIR}/mec_complex_classes.tsv"

python scripts/mec_linkage.py \
  --long "${RESULTS_DIR}/amr_long.tsv" \
  --qc "${RESULTS_DIR}/qc_summary.tsv" \
  --out "${RESULTS_DIR}/mec_linkage.tsv"

python scripts/metadata_completeness.py \
  --metadata data/raw/metadata.tsv \
  --out "${RESULTS_DIR}/metadata_completeness.tsv"

if [ "${MODE}" = "test" ]; then
  echo "Checking control genomes against their known mecA status..."
  python scripts/check_controls.py \
    --expected config/accessions_test.tsv \
    --matrix "${RESULTS_DIR}/amr_matrix.tsv" \
    --long "${RESULTS_DIR}/amr_long.tsv"
fi

echo "Running unit tests..."
pytest -q tests/

echo "Done. Key outputs written to ${RESULTS_DIR}/."
