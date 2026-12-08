#!/usr/bin/env bash
set -e

ROOT=/home/bioinf/Desktop/CODE/INSA/TOOLS/metagenomics-evaluation-pipeline
STUDY=/home/bioinf/Desktop/INSA/Projectos/CLUSTER_EVAL/study/analysis/bacteria/output_study
TAXID_PLAN=/home/bioinf/Desktop/INSA/Manuscripts/Clustering_Clinical_Metagenomics/data/Panel/bacterial_assess.tsv
NCBI_DB=$STUDY/taxa.db
CACHE_DIR=/home/bioinf/Desktop/INSA/Manuscripts/Clustering_Clinical_Metagenomics/manuscript_package/data/results/bacteria/full_analysis/filter_direct_xgb_family/models/cache
RESULTS_DIR=/home/bioinf/Desktop/INSA/Manuscripts/Clustering_Clinical_Metagenomics/manuscript_package/data/results/bacteria

cd "$ROOT"
source .venv/bin/activate
export PYTHONPATH=$(pwd)

# Verify taxa.db exists in output_study
if [ ! -f "$NCBI_DB" ]; then
    echo "ERROR: taxa.db not found at $NCBI_DB"
    exit 1
fi
echo "taxa.db found at $NCBI_DB ($(du -h "$NCBI_DB" | cut -f1))"

# Clean previous outputs for fresh run
rm -rf "$RESULTS_DIR"/bacteria_eda/*
rm -rf "$RESULTS_DIR"/composition_comparison_outputs/*
rm -rf "$RESULTS_DIR"/last_tp_division_outputs/*

mkdir -p "$RESULTS_DIR"/{bacteria_eda,composition_comparison_outputs,last_tp_division_outputs}

echo "[1/5] Sort comparison..."
python3 archive/deployment/model_evaluation/analysis_scripts/compare_sort_strategies.py \
--study_output_filepath "$STUDY" \
--taxid_plan_filepath "$TAXID_PLAN" \
--analysis_output_filepath "$RESULTS_DIR/compare_sort_strategies" \
--tax_level family &
PID1=$!

echo "[2/5] EDA + explanatory..."
python3 deployment/model_evaluation/analysis_data_extractor.py \
--study-output "$STUDY" \
--ncbi-db "$NCBI_DB" \
--output-dir "$RESULTS_DIR/bacteria_eda" \
--explanatory &
PID2=$!

echo "[3/5] Composition model comparison..."
python3 deployment/model_evaluation/analysis_scripts/composition_model_comparison.py \
--output_dir "$RESULTS_DIR/composition_comparison_outputs" \
--input_cache "$CACHE_DIR/training_results_cache.parquet" &
PID3=$!

echo "[4/5] Last TP division prediction..."
python3 deployment/model_evaluation/analysis_scripts/last_tp_division_prediction_second.py \
--output_dir "$RESULTS_DIR/last_tp_division_outputs" \
--analysis_output_filepath "$(dirname "$(dirname "$CACHE_DIR")")" \
--study_output_filepath "$STUDY" &
PID4=$!

echo "[5/5] input_taxon_count_prediction.py"
#/home/bioinf/Desktop/CODE/INSA/TOOLS/metagenomics-evaluation-pipeline/.venv/bin/
python3 archive/deployment/model_evaluation/analysis_scripts/input_composition_prediction.py \
--study_output_filepath "$STUDY" \
--taxid_plan_filepath "$TAXID_PLAN" \
--analysis_output_filepath "$RESULTS_DIR/compare_sort_strategies" \
--tax_level order \
--recall_cache "$CACHE_DIR" \
--verbose &
PID5=$!


echo "PIDs: $PID1 $PID2 $PID3 $PID4 $PID5"
echo "Waiting for all to finish..."
status=0
for pid in "$PID1" "$PID2" "$PID3" "$PID4" "$PID5"; do
    wait "$pid" || status=1
done
if [ "$status" -eq 0 ]; then
    echo "All done."
else
    echo "One or more steps failed."
fi
exit "$status"