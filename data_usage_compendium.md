# Data and Script Usage Compendium

Purpose: identify which data artifacts and scripts in this package (and their producers in the original repository) are needed to reproduce the manuscript. Input to a later trimming of the analysis code.

## 1. Method and definitions

- **Used**: cited in `methods_v2.md`, `results_v2.md`, `supplementary_results_v2.md`, or `figure_legends.md`, directly or through a figure/table legend.
- **Transitive**: not cited, but is an input to a used artifact.
- **Unused**: not cited and not an input to a used artifact.
- **Artifact**: log, cache, lock file, archive, duplicate, bytecode, or empty file.
- **Missing**: cited or required, but absent from the package.
- `deprec/` is excluded from the citation set (not referenced by any v2 file).
- Producer verification: each package script was read in full by a read-only audit; each external-repo producer was located and its outputs grepped. External-repo verification is map-level only (no line-by-line read of the large modules, and the external `compare_sort_strategies`/`esviritu` copies were not diffed against the package copies).

## 2. Cited manuscript artifacts and their producers

### 2.1 Main tables

| Item | Source artifact | Producer (package) | Producer (external repo) | Status |
|---|---|---|---|---|
| Table 1 | `writing/results/tables/table1_classifier_performance.tsv` ← `viral_eda/recall_per_classifier_aggregate.tsv`, `classifier_hit_counts.tsv`, `bacteria_eda/...` | `combine_tables.py` | `analysis_data_extractor.py` (EDA) | Used (viral side ok; RF F1 in Results is separate, see §2.3 S30–S36) |
| Table 2 | `table2_hit_type_distribution.tsv` ← `per_dataset_metrics.tsv`, `aggregate_statistics.tsv` | `combine_tables.py` | `analysis_data_extractor.py` | Used |
| Table 3 | `table3_community_complexity.tsv` ← `per_dataset_metrics.tsv` | `combine_tables.py` | `analysis_data_extractor.py` | Used |
| Table 4 | `viral/esviritu/evaluate/esviritu_sim_evaluation_by_order.tsv` | `viral/esviritu/scripts/evaluate_esviritu_sim.py` | `scripts/evaluate_esviritu_sim.py` | Used. Its `taxa.db` and `metagenomics_utils` inputs are missing from the package (see §5) |
| Table 5 | `samples_benchmark/comparison/comparison_long.tsv` (+ `comparison_excl_zero_positives/`) | `samples_benchmark/scripts/compare_strategies.py` | none found (no `comparison_long` writer in external repo) | Used. Producer exists only in the package copy |

### 2.2 Supplementary tables

| Item | Source | Producer | Status |
|---|---|---|---|
| S1.1–S1.2, S4.2–S4.4 (mixed/quantile models) | `viral_eda/explanatory/model_*_summary.tsv`, `quantile_*_summary.tsv`, bacterial equivalents | external `analysis_data_extractor.py --explanatory` | Used (values; no package table file cited) |
| S1.2, S4.5 (GEE variants A/B/C) | `explanatory/recall_model/recall_variant_{A,B,C}_summary.tsv` | external `analysis_data_extractor.py` | Used |
| S2.1 (spurious by order) | `viral/full_analysis/filter_direct_xgb_order/test_datasets_spurious_composition.tsv` | external `dataset_processor`/`evaluate.py` (via package copy only as data) | Used |
| S2.2 (bacteria output size, precision) | `bacteria/full_analysis/.../test_datasets_summary_results.tsv` | external `evaluate.py` | Used. A candidate package producer `bacteria_pipeline_summary.py` exists; not confirmed as the source of the printed values |
| S2.3 (bacteria recall by stage) | same | same | Used; same caveat |
| S2.4 (coverage-filter loss) | `writing/results/tables/coverage_filter_loss.tsv` | `coverage_filter_loss.py` | Used |
| S2.5 (recall by complexity) | `writing/results/tables/pipeline_recall_by_complexity.tsv` | `pipeline_recall_by_complexity.py` | Used |
| S2.6 (clustering loss) | `writing/results/tables/clustering_recall_loss_summary.tsv`, `_per_dataset.tsv`, `clustering_recall_clashes.tsv`, `clustering_recall_cooccurrence.tsv` | `clustering_recall_loss.py` | Used |
| S2.7 (alias tables) | `comparison_metadata.json` + `compare_strategies.py` constants | `compare_strategies.py` | Used (text/constants) |
| S3.1 (recall feature importance) | `viral/full_analysis/.../models/recall_feature_importances.tsv` | external `RecallModeller.save_feature_importances` | Used |
| S3.2 (bacteria recall model selection) | `bacteria/last_tp_division_outputs/actual_recall_at_index_summary.csv`, `tau_sweep_summary.csv` | external `last_tp_division_prediction_second.py` | Used. Package producer `bacteria_recall_model_selection.py` writes a table that is not cited |
| S3.3 (bacteria clade model comparison) | `bacteria/composition_comparison_outputs/comparison_results.csv` | external `composition_model_comparison.py` | Used |
| S5.1 (viral FN by order) | `writing/results/tables/false_negative_curves.tsv` | `false_negative_curves.py` (viral cfg) | Used |
| S6.1 (bacterial FN by order) | `writing/results/tables/bacterial_false_negative_curves.tsv` | `false_negative_curves.py` (bacteria cfg) | Used |
| S7.1 | none (placeholder) | none | Missing (to be written, not a file) |
| "S1 Table" (clade assignments, Methods/discussion) | none | none | Missing (undefined) |

### 2.3 Figures (main and supplementary)

| Item | Package output | Source input(s) | Producer |
|---|---|---|---|
| Fig 1 (recall, precision per classifier) | `writing/results/figures/Fig1_*.png` | `viral_eda/recall_per_classifier.png`, `precision_per_classifier.png` (+bacteria) | `merge_evaluation_figures.py` ← external `analysis_data_extractor.py` |
| Fig 2 | `Fig2_tp_cross_spurious.png` | `tp_cross_spurious_distribution.png` | same |
| Fig 3 | `Fig3_recall_probability.png` | `explanatory/recall_model/recall_probability_surface.png`, `recall_calibration.png` (viral only) | same |
| Fig 4 | `Fig4_precision_metrics.png` | `full_analysis/.../precision_metrics_boxplot.png` | same ← external `evaluate.py` |
| Fig 5 | `Fig5_recall_improvement.png` | `full_analysis/.../recall_improvement_histogram.png` | same |
| S2 | `viral_eda/precision_global_distribution.png` (+bacteria) | — | external `analysis_data_extractor.py` |
| S3 | `viral_eda/dataset_size_distribution.png` (+bacteria) | — | external |
| S11 | `S11_relindex.png` | `viral_eda/relindex_distribution.png` (+bacteria) | `merge_evaluation_figures.py` |
| S12–S19 (FN curves, densities) | `S12_*.png` … `S19_*.png` | `recall_data.tsv` (+ `Panel/lod_dataset_viral_loads.csv`, outside package) | `false_negative_curves.py` |
| S20–S24 (ROC, landscape, tau sweeps) | `S20_roc_curves.png` … `S24_best_loss_tau1.png` | viral half **MISSING** (`viral/last_tp_division_outputs/` empty); bacterial half present | `merge_evaluation_figures.py` (viral half fails) ← external `last_tp_division_prediction_second.py` |
| S25 | `full_analysis/.../recall_metrics_boxplot.png` | — | external `evaluate.py` |
| S26 | `full_analysis/.../models/recall_model_analysis_results.txt` (no PNG) | — | external |
| S27–S28 | `cutoff_confusion_matrix.png`, `cutoff_error_histogram.png` (bacteria) | — | external `evaluate.py` |
| S29 | `precision_clade_post_histogram.png` (both) | — | external |
| S30–S36 (clade model comparison) | `S30_roc_curves.png` … `S36_training_time.png` | viral half **MISSING** (`viral/composition_comparison_outputs/` empty); bacterial present | `merge_evaluation_figures.py` ← external `composition_model_comparison.py` |
| S37 | `precision_metrics_histograms.png` (both) | — | external `evaluate.py` |
| S38–S39 | `models/shap_summary_plot.png`, `shap_bar_plot.png` (both) | — | external `evaluate.py` (best-effort, may be absent) |
| S40 | `viral/esviritu/evaluate/esviritu_sim_evaluation_per_dataset.tsv`, `esviritu_sim_metric_distribution.png` | `evaluate_esviritu_sim.py` | external `scripts/evaluate_esviritu_sim.py` |
| Diagrams: `diagram-4x.png` (S1 source) | package root | — | external / manual |
| Supp. diagnostics S1 (explanatory) | `viral_eda/explanatory/diagnostic_*.png`, `scatter_predictors_vs_target.png` | — | external `analysis_data_extractor.py --explanatory` |

Figures S4–S10, S21, S24, S29, S34–S36 are defined in legends or in package outputs but **not cited** in v2 text (see §4).

### 2.4 Named inputs cited in text

| Item | Location | Status |
|---|---|---|
| Taxonomy DB | `data/results/viral/taxa.db` | Used (SHA-256 given in Methods) |
| Viral panel | `data/panels/viral_assess.tsv` | Used |
| Bacterial panel | `data/panels/bacterial_assess.tsv` | Used by bacteria pipeline (external path differs; see §5) |
| `refseq_prot.dmnd`, Kraken2/Centrifuge indices | external | Missing from package; external dependency |
| `diagram-4x.png` | package root | Used (Fig S1) |
| `REDO_TASKS.md` | package root | Cited in legends as a working note; not a data artifact |

## 3. Data directories: status summary

### 3.1 `data/results/viral/`

| Path | Status | Notes |
|---|---|---|
| `viral_eda/` (tables + PNGs) | Used | Tables 1–3, Figs 1–2, S2, S3, S11. `recall_per_classifier.tsv` and `classifier_hit_counts.tsv` feed `classifier_performance.tsv` (unused, §3.4) |
| `viral_eda/explanatory/` | Used | Supp S1, Fig 3, FN inputs (`recall_data.tsv`) |
| `viral_eda/explanatory/tp_hit_data.tsv` | Transitive | Input to explanatory models (§S1) |
| `viral_eda/pipeline_metadata.tsv` | Used | Cohort denominators (Methods, results) |
| `full_analysis/filter_direct_xgb_order/` | Used | Fig 4, Fig 5, S25–S29, S37–S39; supp S2.1, S2.4–S2.6, S3.1; also inputs for table scripts |
| `full_analysis/filter_direct_xgb_order/test_datasets_cross_hit_composition.tsv` | Artifact | 1 byte |
| `full_analysis/filter_direct_xgb_order/.~lock.test_datasets_input_df.tsv#` | Artifact | LibreOffice lock |
| `full_analysis/filter_direct_xgb_order/evaluate.log` (16.5 MB) | Artifact | Log |
| `full_analysis/filter_direct_xgb_order/evaluation_results_agent.json` | Unused | Not cited |
| `full_analysis/filter_direct_xgb_order/evaluation_results.json` | Unused (transitive for tables only if read) | Not cited directly |
| `full_analysis/filter_direct_xgb_order/models/composition_rf_bundle.pkl`, `direct_xgb_bundle.pkl`, `taxids_to_use.parquet` | Transitive | Model artifacts; not read by any cited output. Keep only if re-running models |
| `full_analysis/filter_direct_xgb_order/models/shap_interaction_*` | absent in viral | Not applicable |
| `full_analysis/filter_direct_xgb_order/*.png` (cutoff, spurious dotplots, probability, filtering_benefit, recall_error, etc.) | Unused | Not cited (filtering_benefit, probability, spurious dotplots, recall_error* are unused) |
| `full_analysis/output_description.md` | Artifact (doc) | Identical to bacteria copy |
| `full_analysis/scripts/` (3 scripts) | Unused | See §4.2 |
| `esviritu/evaluate/esviritu_sim_evaluation_by_order.tsv` | Used | Table 4 |
| `esviritu/evaluate/esviritu_sim_evaluation_per_dataset.tsv`, `esviritu_sim_metric_distribution.png` | Used | Fig S40 |
| `esviritu/evaluate/esviritu_sim_evaluation_detailed.tsv` (1.7 MB) | Transitive | Input for by-order and per-dataset |
| `esviritu/evaluate/esviritu_sim_evaluation.log`, `*_metadata.json` | Artifact | Log/metadata |
| `esviritu/evaluate/esviritu_sim_evaluation_aggregate.tsv`, `_overall.tsv` | Unused | Numbers in Results (13,481 etc.) may come from these; confirm before trimming |
| `esviritu/evaluate/esviritu_sim_aggregate_metrics.png`, `_recall_by_order.png`, `_tp_fp_fn_totals.png`, `_precision_recall_per_dataset.png` | Unused | Not cited |
| `esviritu/evaluate/*_cache.json` (3) | Artifact | Caches |
| `esviritu/scripts/__pycache__/` | Artifact | |
| `esviritu/scripts/run_esviritu_sim.sh`, `README.md` | Used (driver) | Produces inputs of the evaluator |
| `composition_comparison_outputs/` | **Missing** | Empty. Cited for RF F1 (Results) and S30–S36 |
| `last_tp_division_outputs/` | **Missing** | Empty. Cited for S20–S24 |
| `compare_sort_strategies/composition_prediction/` (11 files) | Unused | `main_results_takeaways.md` says "DATA NOT YET AVAILABLE" (not in v2 text) |
| `compare_sort_strategies/sort_comparison/` (8 files, 1.5 MB TSV) | Unused | Not cited |
| `README.md` (viral) | Artifact (doc) | Negative result on input-count prediction; not cited |
| `taxa.db` | Used | Methods (EsViritu taxonomy) |

### 3.2 `data/results/bacteria/`

| Path | Status | Notes |
|---|---|---|
| `bacteria_eda/` (tables + PNGs) | Used | Tables 1–3, Figs 1–2, S2, S3, S11 (bacteria halves) |
| `bacteria_eda/explanatory/` | Used | S4.2–S4.5, Fig 3 is viral-only |
| `bacteria_eda/pipeline_metadata.tsv` | Used | Denominators |
| `bacteria_eda/recall_per_classifier.tsv` (42 KB) | Transitive | → `classifier_performance` path (unused) |
| `full_analysis/filter_direct_xgb_xgb_order/` | Used | Fig 4, Fig 5, S2.2, S2.3, S25, S27–S28, S37–S39 |
| `full_analysis/.../test_datasets_cross_hit_composition.tsv` | Artifact | 1 byte |
| `full_analysis/.../evaluate.log` (5.8 MB) | Artifact | Log |
| `full_analysis/.../evaluation_results_agent.json`, `evaluation_results.json` | Unused | |
| `full_analysis/.../models/composition_xgb_bundle.pkl`, `direct_xgb_bundle.pkl` | Transitive | Model artifacts |
| `full_analysis/.../models/shap_interaction_*.png` | Unused | Not cited |
| `full_analysis/.../*.png` not cited (spurious dotplots, probability, filtering, recall_rmse, etc.) | Unused | |
| `full_analysis/scripts/` (3 scripts) | Unused | Path points to missing `filter_direct_xgb_family` (§5) |
| `last_tp_division_outputs/` (PNGs, CSVs, parquet) | Used (partial) | Bacterial halves of S20–S24; `actual_recall_at_index_summary.csv`, `tau_sweep_summary.csv` for S3.2. The `summary_results_tau*.csv`, `full_grid_results_*.parquet`, `calibration_*.png`, `loss_curves_*.png`, `list_savings_*.png`, `sensitivity_ratio.png` are Unused |
| `composition_comparison_outputs/` (8 PNG, CSV, TXT) | Used (partial) | S30–S36 bacterial halves; `comparison_results.csv` (S3.3). `classification_report.txt`, `training_time.png` ok |
| `compare_sort_strategies/sort_comparison/` | Unused | |
| `compare_sort_strategies/composition_prediction/` | Artifact | Empty |
| `run_all_analysis.sh` | Used (driver) | Documents the external calls; cannot run here (§5) |

### 3.3 `data/results/samples_benchmark/`

| Path | Status | Notes |
|---|---|---|
| `comparison/comparison_long.tsv` | Used | Table 5 (common-34 rows) |
| `comparison/comparison_metadata.json` | Used | S2.7 alias patterns |
| `comparison/comparison_by_virus.tsv`, `comparison_by_platform.tsv`, `comparison_metrics.tsv` | Transitive / Used | Table 5 is built from `comparison_long.tsv`; metrics values likely from `comparison_metrics.tsv` (not explicit in text) |
| `comparison/comparison_excl_zero_positives/` (6 files) | Used | Sensitivity analysis (Table 5 text); `NOTE_manuscript.md` is an Artifact note |
| `comparison/comparison_threshold_sensitivity.tsv`, `comparison_off_panel.tsv` | Unused (off-panel numbers in Results: 212/146/32 rows; likely source of off-panel counts) | Confirm before trimming |
| `comparison/comparison_esviritu_matches.tsv`, `esviritu_unmapped_species.tsv` | Used (off-panel species list cited in Results) | |
| `comparison/comparison_sample_summary.tsv`, `comparison_sample_coverage.tsv`, `comparison_manifest.tsv`, `comparison.log` | Unused / Artifact | |
| `README.md` (26 KB) | Artifact (doc) | Not cited |
| `scripts/` (compare, map, aggregate, selftests, run_*.sh, setup, templates) | Mixed | See §4.3 |
| `scripts/nohup_run_prjob74559.out`, `__pycache__/` | Artifact | |
| `scripts/selftest_*.py` (7) | Artifact (tests) | Not needed for manuscript outputs |
| `samples_output/`, `references/`, `PRJEB74559_ref_mapping.tsv`, `13073_..._MOESM10_ESM.csv` | **Missing** (in `../data/data_samples/PRJEB74559/`) | Inputs to the samples_benchmark pipeline |

### 3.4 Other `data/` and `writing/results/` artifacts

| Path | Status | Notes |
|---|---|---|
| `data/output_description.md` | Artifact (doc, stale) | Differs from `data/results/documentation/output_description.md`. Not cited |
| `data/results/documentation/*.md` (9 files) | Artifact (doc) | Not cited; `debug_metrics_test2.md` name indicates debug |
| `data/results/bacteria/full_analysis/output_description.md` and viral copy | Artifact (dup) | Identical |
| `data/panels/bacterial_assess.tsv`, `viral_assess.tsv` | Used | Inputs |
| `writing/results/tables/` — used: `table1–3`, `clustering_recall_loss_*` (4), `coverage_filter_loss.tsv`, `pipeline_recall_by_complexity.tsv`, `false_negative_curves.tsv`, `bacterial_false_negative_curves.tsv` (10 files) | Used | |
| `writing/results/tables/` — unused: `bacteria_classifier_precision`, `bacteria_dataset_size_performance`, `bacteria_model_{numreads,total_uniq_reads,taxid_relindex}`, `bacteria_quantile_*` (3), `bacteria_recall_variant_{A,B,C}`, `bacteria_pipeline_recall`, `bacteria_pipeline_summary`, `bacteria_recall_model_selection`, `classifier_performance`, `dataset_size_performance`, `hit_type_summary`, `viral_pipeline_recall`, `viral_pipeline_summary`, `viral_recall_model_selection` | Unused (candidate) | Some numbers may correspond to S2.2/S2.3/S4.x; confirm the source before trimming (§6) |
| `writing/results/tables.zip` | Artifact | Duplicate of `tables/` |
| `writing/results/figures/` — used: `Fig1–5`, `S11`, `S12–S19`, `S20–S24`, `S30–S36` (S25–S29, S37–S40 are sourced from `data/results/*` and are not in this folder) | Used (where regenerable) | `S20–S24` and `S30–S36` on disk may be stale: viral halves cannot be regenerated |
| `writing/results/figures/` — unused: none beyond the above | — | |
| `writing/results/figures.zip` | Artifact | Duplicate |
| `writing/results/deprec/` (5 files) | Artifact (superseded) | Not referenced by v2 |
| `writing/results/scripts/__pycache__/` | Artifact | |

## 4. Scripts

### 4.1 Package: `writing/results/scripts/` (22 .py)

Each row: status = whether the script is needed to regenerate a cited output.

| Script | Writes | Needed? |
|---|---|---|
| `combine_tables.py` | table1, table2, table3 | Needed |
| `clustering_recall_loss.py` | clustering_recall_* (4) | Needed |
| `coverage_filter_loss.py` | coverage_filter_loss.tsv | Needed |
| `pipeline_recall_by_complexity.py` | pipeline_recall_by_complexity.tsv | Needed |
| `false_negative_curves.py` | false_negative_curves.tsv, bacterial_…tsv, S12–S19 PNGs | Needed |
| `merge_evaluation_figures.py` | Fig1–5, S11, S20–S24, S30–S36 | Needed (viral halves of S20–S24, S30–S36 cannot run) |
| `cohort_utils.py` | (helper) | Needed by table scripts |
| `dataset_characteristics.py` | dataset_size_performance.tsv | Unused (not cited) |
| `bacteria_dataset_characteristics.py` | bacteria_dataset_size_performance.tsv | Unused |
| `classifier_summary.py` | classifier_performance.tsv | Unused |
| `hit_type_analysis.py` | hit_type_summary.tsv | Unused (Table 2 comes from `combine_tables.py`) |
| `bacteria_classifier_precision.py` | bacteria_classifier_precision.tsv | Unused |
| `bacteria_explanatory_models.py` | bacteria_model_*, quantile_*, recall_variant_* (9) | Unused as tables (values may feed S4.x; confirm) |
| `bacteria_pipeline_recall.py` | bacteria_pipeline_recall.tsv | Unused as file (may feed S2.3; confirm) |
| `bacteria_pipeline_summary.py` | bacteria_pipeline_summary.tsv | Unused as file (may feed S2.2; confirm) |
| `bacteria_recall_model_selection.py` | bacteria_recall_model_selection.tsv | Unused (may feed S3.2; confirm) |
| `viral_pipeline_recall.py` | viral_pipeline_recall.tsv | Unused |
| `viral_pipeline_summary.py` | viral_pipeline_summary.tsv | Unused |
| `viral_recall_model_selection.py` | viral_recall_model_selection.tsv | Unused; **currently fails** (missing input) |
| `verify_bacteria_aggregates.py` | stdout only | Verification only; keep or drop |
| `verify_viral_aggregates.py` | stdout only | Verification only |
| `verify_composition_prediction.py` | stdout only | Unused (viral composition-prediction negative result not in v2) |
| `scripts_documentation.md` | — | Documentation (659 lines; not verified against code) |

### 4.2 Package: `data/results/*/full_analysis/scripts/` (6 .py + 2 READMEs)

| Script | Writes | Needed? |
|---|---|---|
| `analysis_clades.py` (bacteria, viral) | clade_precision_comparison.tsv, clade_recall_improvement.tsv, feature_importance_summary.tsv, red_*.png, feature_importance_combined.png | Unused (no cited output); outputs missing |
| `analysis_filtering.py` (bacteria, viral) | recall_improvement_pipeline.tsv, recall_error_by_division.tsv, mapping_savings_summary.tsv, red_*.png, mappings_saved_vs_recall.png, recall_vs_last_relindex.png, recall_model_r2_per_division.png | Unused (outputs not cited). Path bug in bacteria copy |
| `analysis_precision_spurious.py` (bacteria, viral) | raw_precision_purity_summary.tsv, output_size_summary.tsv, spurious_by_family_summary.tsv, red_precision_metrics_stacked.png, spurious_*.png, output_size_distribution.png | Unused. Path bug in bacteria copy |
| `README.md` (x2, identical) | — | Artifact |

All six scripts write to `analysis_output/` under the domain's `filter_direct_xgb_*` folder. No such directory exists in the package.

### 4.3 Package: `data/results/samples_benchmark/scripts/` and `data/results/viral/esviritu/scripts/` and `data/results/bacteria/run_all_analysis.sh`

| Script | Role | Needed? |
|---|---|---|
| `compare_strategies.py` | Writes comparison_* (Table 5, S2.7 aliases, off-panel) | **Needed** (sole producer of Table 5 in package) |
| `run_compare_strategies.sh` | Driver for `compare_strategies.py` | Needed if the compare step is re-run; defaults point to missing files |
| `map_references.py`, `run_map_references.sh` | Reference mapping → `mapping_statistics.tsv` | Upstream of Table 5 baseline. Needed to regenerate baseline; its default refs path is missing |
| `aggregate_mapping_results.py` | Aggregated mapping TSV | Upstream; not in package output list |
| `check_dirs.py` | Directory check | Unused |
| `compress.sh`, `downsample.sh`, `dl_reads.sh`, `deplete_reads_paired.sh` | Read download/prep | Upstream; not required for manuscript outputs in package (inputs external) |
| `setup_esviritu.sh` | EsViritu DB setup | Upstream dependency |
| `run_esviritu.sh` | EsViritu runner | Needed to regenerate EsViritu detections |
| `run_analyze_samples.sh` | Runs external `analyze_samples.py` | Upstream of in-house predictions used in Table 5 (`all_predictions*.csv`) |
| `run_prjeb74559.sh`, `templates/deploy_CMC.sh`, `templates/*` | Deploy the Nextflow pipeline | Upstream |
| `selftest_*.py` (7) | Self-tests | Artifact (not needed for outputs) |
| `__pycache__/` | Artifact | |
| `viral/esviritu/scripts/evaluate_esviritu_sim.py` | Table 4, S40 | **Needed** |
| `viral/esviritu/scripts/run_esviritu_sim.sh`, `README.md` | Runner | Needed for EsViritu regeneration |
| `bacteria/run_all_analysis.sh` | Driver calling 5 external scripts | Needed to regenerate bacteria EDA/explanatory/last-TP/composition outputs; currently aborts (§5) |

### 4.4 External repository: `metagenomics-evaluation-pipeline` (map only)

Producers of cited outputs (existence verified; not trimmed):

| Producer | Path (repo root relative) | Writes (used outputs) |
|---|---|---|
| Main evaluator | `deployment/model_evaluation/evaluate.py` (+ imported modules, not traced) | `test_datasets_*.tsv`, `*_summary_statistics.tsv`, `evaluation_results*.json`, `pipeline_metadata.tsv`, `precision_*.png`, `recall_*.png`, `probability_metrics_boxplot.png`, `filtering_benefit.png`, `cutoff_*.png`, `spurious_*`, `models/*` (SHAP, feature importances, bundles) |
| EDA / explanatory extractor | `deployment/model_evaluation/analysis_data_extractor.py` | `<domain>_eda/*` (per_dataset_metrics, aggregate_statistics, classifier_hit_counts, recall_per_classifier(_aggregate), pipeline_metadata, PNGs); `explanatory/*` (tp_hit_data, model_*/quantile_*_summary, diagnostic_*, recall_variant_*, recall_calibration, recall_probability_surface, scatter) |
| Recall-gap diagnostic | `deployment/model_evaluation/analysis_scripts/diagnose_recall_gap.py` | `recall_gap_*.tsv`, `recall_gap_buckets.png`. **Not cited in manuscript** |
| Sort strategies | `deployment/model_evaluation/analysis_scripts/compare_sort_strategies.py` | `sort_strategy_comparison_*.tsv`, comparison_*.png (sort_comparison/). **Not cited** |
| Composition comparison | `deployment/model_evaluation/analysis_scripts/composition_model_comparison.py` | `comparison_results.csv`, classification_report.txt, PNGs (S30–S36). Cited |
| Last-TP division | `deployment/model_evaluation/analysis_scripts/last_tp_division_prediction_second.py` | `actual_recall_at_index_summary.csv`, `tau_sweep_summary.csv`, `summary_results_tau*.csv`, `roc_curves.png`, `recall_landscape.png`, `tau_sweep_*.png` etc. Cited (S3.2, S20–S24) |
| Input-composition prediction | `deployment/model_evaluation/analysis_scripts/input_composition_prediction.py` | `metrics_*.csv`, `detailed_predictions.tsv`, PNGs. **Not cited** (negative result, §3.1 viral README) |
| Debug | `deployment/model_evaluation/analysis_scripts/debug_metrics_test2.py` | Artifact (`debug_metrics_test2.md` name) |
| Samples analysis | `deployment/analysis/analyze_samples.py` | `all_predictions*.csv`, `summary.tsv`, `cluster_statistics.tsv`, `metadata.json`, plots. Feeds Table 5 in-house predictions |
| Mapping stats | `deployment/mapping/mapping_statistics.py`, `aggregate_mapping_statistics.py` | `mapping_statistics*.tsv` (upstream of Table 5 baseline) |
| EsViritu evaluator (repo copy) | `scripts/evaluate_esviritu_sim.py` | Same outputs as package copy. Not diffed |
| Classification | `classification/classify.sh`, `main.py` | Upstream (per-classifier outputs) |
| Clustering | `clustering/mapping_to_matrix/`, `clustering/utils/` | Upstream (overlap manager, clade objects) |
| Simulation | `simulate/main.py` | Upstream (read simulation) |
| Shell drivers | `run_bacteria_analysis.sh`, `bact_compare_sort.sh` | Drivers. `bact_compare_sort.sh` uses `python3 -m ...compare_sort_strategies.py` (invalid module name; likely fails; flagged only) |

Gaps between repo and package:
- `comparison_long.tsv`, `comparison_metrics.tsv`, and the other `samples_benchmark/comparison/` files are written only by the package copy `samples_benchmark/scripts/compare_strategies.py`. No repo writer matches these names.
- The package's `full_analysis/scripts/analysis_*.py` (not cited) have no repo equivalent confirmed.
- The package's `writing/results/scripts/` are manuscript-table generators; they have no repo counterpart.

## 5. Missing or broken items (blocking regeneration)

1. **Viral composition comparison** (`viral/composition_comparison_outputs/`): empty. Blocks Results RF F1 citation and S30–S36 viral halves.
2. **Viral last-TP outputs** (`viral/last_tp_division_outputs/`): empty. Blocks S20–S24 viral halves; `viral_recall_model_selection.py` fails.
3. **Bacteria `full_analysis/scripts/*`**: `BASE` = `filter_direct_xgb_family` (absent; actual `filter_direct_xgb_xgb_order`).
4. **`run_all_analysis.sh`**: requires `.venv`, external `CACHE_DIR` (`filter_direct_xgb_family/models/cache`) and an external recall cache. Aborts at line 12 on this host.
5. **`samples_benchmark` defaults**: `references/`, `samples_output/`, `PRJEB74559_ref_mapping.tsv`, `13073_…MOESM10_ESM.csv` are under `../data/data_samples/PRJEB74559/`, not in the package. Inputs also rely on `/home/insaflu/...` host paths.
6. **EsViritu evaluator**: needs `viral/esviritu/taxa.db` and `metagenomics_utils` (missing); default evaluation dir is `evaluation/` but outputs are in `evaluate/`.
7. **`false_negative_curves.py`** reads `../data/Panel/lod_dataset_viral_loads.csv` (outside package; present in parent project).
8. **Undefined manuscript references**: "S1 Table" (Methods, Discussion), "Supplementary Table X" (Methods, dates of download), "Supplementary Table S7.1" (placeholder), "Supplementary References" (Methods).
9. **Refseq / Kraken2 / Centrifuge / KrakenUniq** indices and versions: external, not in package (Methods placeholders).
10. **Stale-or-unverified figure copies**: `figures/S20_*`, `S30_*` etc. may not match current source data; `figures/` and `figures.zip` should be regenerated together.

## 6. Items needing confirmation before trimming

These are cited numbers whose source file is not explicit in the text. Do not trim until confirmed:

- Results "13,481 TP / 161 FP / 2,994 cross-hits" (EsViritu): likely `esviritu_sim_evaluation_aggregate.tsv` / `_overall.tsv`; text gives no file.
- Off-panel counts (212 rows, 146 phage, 32 anellovirus; EsViritu 95 rows): likely `comparison_off_panel.tsv`.
- Supp S2.2 / S2.3 bacteria values: likely `bacteria_pipeline_summary.tsv` / `bacteria_pipeline_recall.tsv` (package scripts), or computed directly from `test_datasets_summary_results.tsv`.
- Supp S4.2–S4.5 bacterial GEE tables: source is `explanatory/recall_model/recall_variant_*_summary.tsv` (used) but also `bacteria_recall_variant_*.tsv` (unused copies). Confirm which one the text used.
- Supp S3.2 viral vs bacterial model selection: `*_recall_model_selection.py` outputs are not cited as files.
- Table S2.1 per-order counts (sum 493) vs text 2,546 rows: unresolved (see prior audit).
- Viral clade-stage numbers in `main_results_takeaways.md` differ from `results_v2.md` (not in the v2 citation set; out of scope for this compendium).

## 7. Summary counts

- Cited main tables: 5 (1–5). Supplementary tables with a file source: about 12 (S2.4, S2.5, S2.6, S3.2, S3.3, S5.1, S6.1, S2.1 and others via raw outputs).
- Used figures (regenerable on disk): Figs 1–5, S2, S3, S11, S12–S19, S25–S29, S37–S40. Partially regenerable: S20–S24, S30–S36 (bacterial halves only).
- Package scripts needed: about 9 of 22 in `writing/results/scripts/` (`combine_tables`, `cohort_utils`, `clustering_recall_loss`, `coverage_filter_loss`, `pipeline_recall_by_complexity`, `false_negative_curves`, `merge_evaluation_figures`, plus the `verify_*` checks as optional). Unused: the rest.
- Package `data/results` scripts needed: `compare_strategies.py`, `evaluate_esviritu_sim.py`, `run_esviritu_sim.sh`, `run_all_analysis.sh` (broken), upstream samples drivers. Unused: `full_analysis/scripts/*` (6), `selftest_*` (7), dataset/classifier/hit-type table scripts.
- External repo: evaluator, EDA extractor, last-TP and composition comparison scripts, and upstream stages (classification, clustering, simulation, mapping, analyze_samples) are needed to regenerate. `diagnose_recall_gap.py`, `compare_sort_strategies.py`, `input_composition_prediction.py`, `debug_metrics_test2.py` are not cited.
