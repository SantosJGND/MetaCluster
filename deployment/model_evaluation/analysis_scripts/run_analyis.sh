#!/usr/bin/env bash
set -e

ROOT=/home/ddi/TOOLS/MetaCluster
STUDY=/home/ddi/STUDIES/MetaCluster/Sims/bacteria/filter_01/output_study
TAXID_PLAN=/home/ddi/STUDIES/MetaCluster/Sims/panels/bacterial_assess.tsv
NCBI_DB=$STUDY/taxa.db
CACHE_DIR=/home/ddi/STUDIES/MetaCluster/evaluation/filter_direct_xgb_order/models/cache
RESULTS_DIR=/home/ddi/STUDIES/MetaCluster/analysis
TAXON_LEVEL=order

cd "$ROOT"
source .venv/bin/activate
export PYTHONPATH=$(pwd)

mkdir -p "$RESULTS_DIR"/{bacteria_eda,composition_comparison_outputs,last_tp_division_outputs}

echo "[1/3] EDA + explanatory..."
python3 deployment/model_evaluation/analysis_data_extractor.py \
--study-output "$STUDY" \
--ncbi-db "$NCBI_DB" \
--output-dir "$RESULTS_DIR/bacteria_eda" \
--explanatory

echo "[2/3] Composition model comparison..."
python3 deployment/model_evaluation/analysis_scripts/composition_model_comparison.py \
--output_dir "$RESULTS_DIR/composition_comparison_outputs" \
--input_cache "$CACHE_DIR/training_results_cache.parquet"

echo "[3/3] Last TP division prediction..."
python3 deployment/model_evaluation/analysis_scripts/last_tp_division_prediction_second.py \
--output_dir "$RESULTS_DIR/last_tp_division_outputs" \
--analysis_output_filepath "$(dirname "$(dirname "$CACHE_DIR")")" \
--study_output_filepath "$STUDY"

echo "All done."
