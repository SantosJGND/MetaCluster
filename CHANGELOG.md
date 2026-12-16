# Changelog

## [1.0.0] - 2026-07-01

### Added

- **`main.nf` entry point** — root-level workflow dispatcher supporting `benchmark` (default) and `classify_only` workflows via the `--workflow` parameter.
- **Root `nextflow.config`** — consolidated DSL2 configuration with conda profile, resource defaults, and process-specific environment mappings, replacing per-module config scatter.
- **Known limitations section** in README — documents the skipped Kraken tree processing test as a known issue.
- **Data availability section** in README — placeholder for publication results archive.
- **Reproducibility section** in README — documents tested software versions and pinned dependencies.

### Changed

- **Version bump** — `0.1.0` → `1.0.0` (first stable release matching publication).
- **CITATION.cff** — updated `date-released` to `2026-07-01`, version to `1.0.0`.
- **`.gitignore`** — added `nextflow_dag.html`, `clade_precision_diagnostics.csv`, `local_evaluation/` to ignore list.

### Removed

- **Tracked artifacts** — `nextflow_dag.html` removed from git tracking.
- **`local_evaluation/`** — empty directory removed.

## [Unreleased]

### Added

- **Explicit exclusion of completely unmapped viral taxa (2026-12-16)** — `metagenomics_utils/taxon_exclusions.py` defines `EXCLUDED_TAXIDS = {12082, 3052310}` (Poliovirus and Lassa virus). These two taxa were completely unmapped in the 219-dataset viral held-out analysis (47/47 and 39/39 TP occurrences with zero coverage; all `n_clean_matches=1`; 86/195 = 44.1% of zero-coverage TP rows). The exclusion is applied to input truth loading, m-stats/leaf outputs, clade predictions, clade precision/recall and recall metrics, EDA extraction, and the training cache key (`ModelTrainer._compute_cache_key`); training and evaluation are regenerated with the same filtered taxon set. **Recheck before the next analysis** whether these taxa remain completely unmapped and whether any other taxa meet the criterion; update the code/docs list if needed. The removal effect on clade precision/recall comes from removing them from the denominators, predictions, and retrained model inputs.
- **Covered-assembly best-match preference** — `_compute_best_matches` (`metagenomics_utils/overlap_manager/node_stats.py`) now sorts each `best_match_taxid` group by `coverage>0` before `best_match_score`/`coverage`/`error_rate`, so a **covered** assembly is marked `best_match_is_best` whenever one exists. Raises `recall_baseline_cov_filtered` where a taxid's top-scored assembly had `coverage == 0` but a covered assembly exists; `recall_baseline` unchanged (every group still emits one best row). Best rows also feed precision, `is_trash`/`is_crosshit`, purity, and composition, so metrics are not comparable with pre-change runs. Single-candidate groups (F4 case) unchanged.
- **Recall summary statistics outputs** — `evaluate.py` now writes `recall_summary_statistics.tsv` and (when any dataset fails the gate) `recall_complete_summary_statistics.tsv` via `BatchEvaluator.save_summary_statistics()`, and calls `write_agent_output()` so `evaluation_results_agent.json` (aggregate mean/median/std/quartiles incl. recall) is actually produced.
- **Baseline recall-gap decomposition** — `test_datasets_summary_results.tsv` gains `recall_baseline_cov_gap` (`baseline − cov_filtered`), `recall_classification_credit` (`baseline − assembly`), and `recall_zero_coverage_loss` (`assembly − cov_filtered`) so the classification-aware vs coverage-filtered recall drop is attributable per dataset.

- **Fail-hard assembly validation gate** — `reference_management/main.py retrieve` gains `--min_uniq_reads` (default 1) and `--no_fail_on_missing` (fail-on-missing is the default). Every classified taxid with `uniq_reads >= min_uniq_reads` must resolve to an assembly via the local store or one round of NCBI fallback; otherwise `retrieve` writes `unmatched_classified_taxids.tsv`, logs the failure, and exits non-zero. `deployment/classify/classify.nf` threads `min_uniq_reads`/`fail_on_missing_assemblies` into its `ExtractReferenceSequences` process, so a dataset with unresolvable classified taxa fails before mapping and is never produced. Root-cause finding (dataset_0848_plan, all 8 input taxa resolved locally in ~4 s) confirmed the drop was caused by a store mismatch at runtime, not the matching code — the gate turns that silent 0-recall output into an explicit failure.
- **Two-step deployment scripts** — `deployment/workflows/deploy_workflows.sh` (combined) is superseded by `deploy_simulate.sh` and `deploy_classify_map.sh`: independent, resumable simulation and classify/map/map steps; remote `/home/insaflu/...` paths are overridable via env vars (`TABLES_DIR`, `OUTPUT_DIR`, `PARAMS_FILE`, `DEPLOYMENT_HOME`, `CONDA_PATH`, `VENV_PATH`, `PROJECT_PYTHONPATH`).
- **Incomplete-dataset accounting** — `deploy_classify_map.sh` records classify failures in `{output_dir}/incomplete_datasets.tsv`; `analysis_data_extractor.load_incomplete_datasets()` reads it and reports an explicit `incomplete`/`incomplete_datasets` bucket in `pipeline_metadata.tsv`. Incomplete datasets never produce output and are excluded from final recall/precision analysis.
- **Assembly-completeness filter for recall/denominator analyses** — new shared `data_loader.passes_assembly_completeness(study_output, ds, min_uniq_reads=1, max_missing_pct=5.0)`: a dataset passes when at most `max_missing_pct`% of detected taxids with `uniq_reads >= min_uniq_reads` in `*_merged_classification.tsv` are absent from `output/matched_assemblies.tsv`. Filter is **on by default** (`--require-complete-assemblies`, escape with `--allow-incomplete`, detection threshold via `--min-uniq-reads`, unmatched tolerance via `--max-missing-refs-pct` default 5) and, scoped to recall/denominator-facing outputs only (precision/composition is unaffected):
  - `analysis_data_extractor.py` — `recall_per_classifier.tsv`, `recall_data.tsv` (GEE recall-model training), and `aggregate_statistics.tsv` restricted to passing datasets; `per_dataset_metrics.tsv` gains an `assembly_complete` column; `pipeline_metadata.tsv` records `recall_analysis_datasets`/`assembly_incomplete_excluded`.
  - `evaluate.py` — recall-model training matrices (`ModelTrainer(..., recall_folders=)`) and recall-facing plots (`ResultVisualizer(..., require_complete_assemblies=)`); `DatasetResult.assembly_complete` flows into `test_datasets_summary_results.tsv` and evaluation metadata.
  - `analysis_scripts/diagnose_recall_gap.py` and `compare_sort_strategies.py` — same default-on gate for their recall diagnostics/training.
  - Impact (virus study, 1690 datasets): 128 (7.8%) pass study-wide; 35 of the 431 locally-present final-analysis test datasets pass; all 18 orders retained. Pre-fix runs mostly fail from the environmental store/NCBI mismatch, not bad data, so a re-run with the corrected store flips most datasets to pass.

- **Per-reference loss attribution tables** — new `deployment/model_evaluation/reference_details.py` answers *which* references were lost and *why*, not just how many. `test_datasets_input_df.tsv` keeps its historical 12 columns (`sample`, `taxid`, `reads`, `mutation_rate`, `order`, `family`, `genus`, `match_index`, `match_coverage`, `found_in_recall_filter`, `found_in_fixed_filter`, `data_set`) in order and appends classifier evidence, best-match leaf statistics, per-stage clade membership and an ordered `loss_stage` bucket; the new `test_datasets_reference_leaves.tsv` holds one row per `(data_set, taxid, assembly)` so every `loss_stage` can be traced to the leaves behind it. `loss_stage` is a first-match cascade reusing the `absent_classification` / `classified_no_assembly` / `assembly_no_coverage` / `assembly_zero_reads` names of `analysis_scripts/diagnose_recall_gap.py`, alongside independent `recalled_*` / `lost_*` / `survived_post_cleanup` flags that report every applicable condition instead of copying the cascade. Everything keys on `m_stats["best_match_taxid"]` — the same column `metrics.compute_recall` uses — and `n_clean_matches` reproduces the recall criterion exactly. `reference_leaves` is carried through `DatasetResult`/`EvaluationResult` and aggregated by `BatchEvaluator` (`_order_legacy_input_df()` re-establishes the legacy column prefix). Building the tables is best-effort: a failure logs a warning and traceback and emits the row without the new columns instead of failing the dataset.

### Fixed

- **Dead `recall_baseline > 0` filter in precision plots** — `plot_precision_comparison` (`visualization.py`) built a masked frame that was immediately overwritten by the unfiltered melt; the filter now applies, aligning `precision_metrics_boxplot.png` / `precision_metrics_histograms.png` with `plot_precision_distribution`.
- **`OverlapManager.new_tree_from_distance_matrix()` empty m_stats_matrix** (`manager.py:310`) — added `max(1, ...)` guard around `int(n_rows * max_proportion)` to prevent `index_keep = 0` truncation when `max_proportion * n_rows < 1.0`
- **`traversal_with_clustering_fixed()` skips isolated nodes** (`om_models.py:2827`) — added `or out_degree(node) == 0` to the stop-branch guard, matching `traversal_with_prediction` behavior for single-leaf trees
- **`_predict_clades_postcleanup` guard too strict** (`dataset_processor.py:507`) — relaxed `shape[0] < 2` → `< 1`; single-leaf trees now processable
- **`_make_column_transformer()` missing pandas output** (`om_models.py:2272`) — `set_output(transform="pandas")` + `verbose_feature_names_out = False` to fix sklearn feature name mangling
- **`LRCompositionModeller.fit()` missing `_feature_names`** (`om_models.py:2574`) — stores `stats_cols` for downstream feature name alignment
- **Recall systematically under-measured** — investigation on the virus study (14k input taxa) showed only ~31% of input taxa were counted as recalled although the classifier detected ~83%; buckets: 26% absent from classification, **67% classified but with no matched assembly**, 6% matched but lost downstream. Code-side fixes:
  - **Classification-aware recall** (`metrics.compute_recall(..., extra_detected_taxids=)`) — an input taxid now counts as recalled if it is best-matched in the m-stats matrix *or* the classifier called it with `uniq_reads > 0` (`dataset_processor.load_classifier_detected_taxids`). Assembly-based recall is kept as a secondary metric: new `RecallMetrics.recall_assembly_raw` / `recall_classification_raw`, summary columns `recall_baseline_assembly` / `recall_baseline_classification`, per-dataset `recall_assembly` / `recall_classification` and per-taxid `recalled_assembly` / `recalled_classification` in `recall_data.tsv`. `RecallMetrics.from_dict()` tolerates missing/extra keys.
  - **`recall_raw` was silently coverage-filtered** (`node_stats._compute_best_matches`) — the best-marking loop skipped `coverage == 0` leaves, making `recall_baseline` identical to `recall_baseline_cov_filtered` in 439/439 datasets. Zero-coverage leaves are now eligible as best matches; only `recall_cov_filtered` applies the `coverage > 0` filter.
  - **Exact-taxid shortcut** (`node_stats.find_best_match`) — a leaf whose taxid equals an input taxid is scored 1.0 at species level without a lineage lookup (previously a missing lineage silently scored 0.0). `_compute_best_matches` now logs a warning listing input taxids missing from the lineage cache.
  - **Symmetric lineage score** (`ncbi_tools.compare_lineages`) — score is `shared_prefix / min(len(lineage1), len(lineage2))` instead of `/ len(lineage1)`, so a leaf with extra sub-species ranks no longer falls below `min_taxonomic_score=0.7` against its own species. Guards against division by zero when one lineage is empty.
  - **Extractor resolved lineages for input taxids only** (`analysis_data_extractor.main`) — matched-assembly (leaf) taxids were never passed to `resolve_lineages`, so `compare_lineages_relative` scored 0.0 for every leaf whose taxid differed from an input taxid; only exact-taxid leaves could ever be recalled. New `collect_all_matched_taxids()` is unioned with the input taxids before resolution. On the virus study this alone (with F3–F5) raises per-taxid assembly recall from 0.305 to 0.564 with 3,012 gains and 3 benign tie reassignments.
  - **Robust assembly-store lookup** (`reference_utils.AssemblyStore.retrieve_local_assembly`) — falls back from the exact `{taxid}_{accession}_sequence.fasta.gz` name to any sequence file in the taxid directory containing the accession, then to any directory in the store containing the accession. `match_taxid_to_assembly` records unmatched rows in `AssemblyStore.last_failed_taxids` and logs the unmatched share; `reference_management/main.py retrieve` writes `unmatched_taxids.tsv` next to `matched_assemblies.tsv`.

- **`loss_stage` contradicted the reported recall** — a reference the classifier had already found (`uniq_reads > 0`) but whose only assembly leaves were trash was labelled `classified_no_assembly`, i.e. a recall loss, even though `compute_recall` counted it as recalled. On the real study 12 of 14 references landed in that bucket, so the funnel disagreed with `recall_baseline` by construction. `loss_stage` now uses the same classification-aware definition and satisfies the invariant `recalled_classification_aware == loss_stage not in ("absent_classification", "classified_no_assembly")`; classifier-credited, assembly-unmatched references are `survived_classifier_only`, and the new `recalled_classification_aware` / `recalled_assembly` / `recalled_classifier_only` flags make the decomposition directly assertable. Classifier credit follows `analysis_data_extractor.load_classifier_detected_taxids()` exactly, including the legacy case where the classification table has no `uniq_reads` column and *every* listed taxid counts as detected — the new `classifier_reads_available` column separates that from "zero reads", so `classifier_uniq_reads` stays `NaN` (not `0`) when unavailable. `no_best_match` and `best_match_trash` were removed from the cascade as unreachable (a reference with leaves always has a best match; a clean match implies the best leaf is not trash) and are reported via the `lost_no_best_match` / `lost_best_match_trash` flags and the `n_clean_matches` / `is_trash_best` columns instead.
- **`reference_details` table construction fixes** — `EvaluatorConfig.study_output_filepath` is a `Path`, so the `os.path.join` readers now require `os.fspath()` (this crashed the tracking tables outright); the leaf table keyed leaves on m_stats' own `taxid` — the *assembly* taxid — which collided references sharing an assembly, so it now keys on `best_match_taxid` with `assembly_taxid` carried alongside; `matched_assemblies.tsv`'s `taxid` column holds the matched *assembly's* taxid rather than the input reference's, so joining input taxids on it reported that nothing was ever matched; disabled recall/fixed filters still marked every leaf as lost; legacy classification schemas (0/1 `classification` flag, `classifier_*` columns) were read as read counts; string columns raised pandas `FutureWarning`s; an empty leaf table lost its header; and `BatchEvaluator` appended `data_set` after the new columns, breaking the 12-column legacy prefix in the aggregated table.

### Changed

- **`dataset_processor.py` redundant `get_m_stats_matrix` calls** — called once in `process()`, passed as param to `_compute_baseline_metrics()` and `_apply_recall_filter()`, eliminating 2 redundant calls per dataset
- **Cache key invalidation** (`models.py`) — `save_cached_data()` writes a `config_hash.txt` checksum; `load_cached_data()` rejects stale caches on config change
- **`__getstate__`/`__setstate__` on 4 custom model classes** (`RecallModeller`, `GPCLFThreshold`, `ClusteringPipeline`, `BaseCompositionModeller`) — strips training-only attributes (`X_test`, `y_test`, `study_`, training DataFrames, etc.) from serialized pickles; `__setstate__` re-inits defaults. Existing models must be retrained.
- **Lazy imports in `metagenomics_utils`** — `networkx`, `NCBITaxonomistWrapper`, `OverlapManager` moved from module-level to inside training-only functions; `overlap_manager/__init__.py` uses `__getattr__` for `OverlapManager`/`merge_*`; `metagenomics_utils/__init__.py` no longer re-exports `ncbi_tools` or `OverlapManager`. `from __future__ import annotations` added to `node_stats.py` and `om_models.py`.
- **Assembly-completeness gate tolerance + skip** — `reference_management/main.py retrieve` gains `--max_missing_pct` (default 5): a dataset is **skipped** (exit code 3, `DATASET_SKIPPED.txt` marker) only when more than `max_missing_pct`% of qualified references (`uniq_reads >= min_uniq_reads`) lack a matched assembly; at/below the threshold it proceeds with the matched subset. `deployment/classify/classify.nf`/`classify_only.nf` forward `params.max_missing_references_pct` (default 5); `deploy_classify_map.sh` maps exit 3 to `too_many_missing_references` in `incomplete_datasets.tsv` **without** failing the run (exit 0). The evaluator mirrors the tolerance: `passes_assembly_completeness(..., max_missing_pct=5.0)` and new `--max-missing-refs-pct` CLI (default 5) in `analysis_data_extractor.py`, `evaluate.py`, `batch_evaluator.py`/`dataset_processor.py`, `diagnose_recall_gap.py`, `compare_sort_strategies.py`.

- **`DatasetProcessor` clade helpers return their frames explicitly** — `_predict_clades_precleanup()` → `(result, clades_df)`, `_predict_clades_postcleanup()` → `(result, clades_df, fixed_clades_df)` and `_apply_recall_filter()` → `keep_index`, instead of mutating a shared `stage` dict, so the loss-attribution tables consume each stage's clade frame without reaching into processor internals.

### Removed

- **Cross-hit-specific columns from the per-reference tables** — `n_crosshit_leaves`, `is_crosshit_best`, `is_crosshit`, `cross_hit_match`, `crosshit_match_score`, `crosshit_match_level` and `crossh_hit_dist` are no longer emitted in `test_datasets_input_df.tsv` / `test_datasets_reference_leaves.tsv`. The cross-hit model, `_apply_crosshit_cleanup` and the `cross_hit_*` summary metrics are unaffected; cross-hit state remains visible upstream in m_stats and through the `n_clean_matches` criterion.
- **`predict_recall_cutoff_vars` from training pipeline** (`models.py`) — deprecated function call and `recall_results_cache.parquet` removed
- **`biopython`, `matplotlib`, `optuna` from `ml_api/requirements.txt`** — no longer needed at inference time.
- **Unused recall variants** — `morf`, `moxgb_optimized`, `morf_optimized`, `monn_optimized` (`InjectModellerInterface` in `om_models.py`) and `direct` (`CutoffRecallModeller`). Remaining recall choices: `xgb`, `direct_xgb`, `gp_clf`. Verbatim copies in `archive/removed_code/`.
- **Non-manuscript analysis scripts** — `compare_sort_strategies.py`, `input_composition_prediction.py`, `debug_metrics_test2.py`, `diagnose_recall_gap.py` and their docs moved to `archive/deployment/model_evaluation/analysis_scripts/`; `bact_compare_sort.sh` moved to `archive/root_scripts/`. Drivers `run_bacteria_analysis.sh` and `analysis_scripts/run_analyis.sh` no longer call them.
- **Tests** — `TestDiagnoseRecallGap` (`test_recall_fixes.py`) and the `CutoffRecallModeller` feature-importance test removed with the code they covered.
- **Heavy files from Docker image** — `ncbi_tools.py`, `reference_utils.py`, `core.py`, `dataframe_utils.py` deleted from `COPY` in `deployment/ml_api/Dockerfile`.

### Added

- **Per-taxid recall GEE models** (`deployment/model_evaluation/analysis_data_extractor.py`) — `collect_recall_data()` builds per-taxid binary recall records inside `process_dataset()`; `fit_recall_gee()` fits Binomial GEE (`statsmodels.GEE`, `family=Binomial`, `cov_struct=Independence`, `groups=data_set`); `save_recall_summary()`, `plot_recall_calibration()`, `plot_recall_surface()` produce coefficient tables, calibration/ROC curves, and probability surface plots. Three formula variants in `RECALL_FORMULAS`: A (`~ log_reads + mutation_rate + I(mutation_rate²) + C(order)`), B (`~ log_reads * mutation_rate + I(mutation_rate²) + C(order)`), C (`~ log_reads + mutation_rate + C(order)`).
- **`I(mutation_rate²)` quadratic term** — added to all three mixed model formulas (`fit_tp_mixed_model`, `fit_tp_relindex_mixed_model`) and all three quantile formulas (`fit_tp_upper_quantile`).
- **TP relindex mixed model** (`fit_tp_relindex_mixed_model()`) — MixedLM with logit-transformed `taxid_relindex` as target, formula `log_target ~ log_reads + mutation_rate + I(mutation_rate²) + coverage`.
- **Upper quantile regression** (`fit_tp_upper_quantile()`, `save_quantile_summary()`, `plot_quantile_diagnostics()`) — 95th-percentile QuantReg for all three targets with logit (relindex) or log1p (count) transforms.
- **`taxid_relindex` to scatter pairplot** — added to `plot_tp_scatters()` column list.
- **Recall model README** (`explanatory/recall_model/README.md`) — documents data construction, GEE method, coefficient tables for all three variants with order effects, calibration/ROC, probability surface, and file manifest.
- **Recall surface replay + order-average** (`analysis_data_extractor.py`) — `plot_recall_surface()` now draws one contour panel per variant (previously only the last variant was plotted); new `plot_recall_surface_from_saved()` reconstructs the surfaces purely from the saved `recall_data.tsv` + `recall_variant_{A,B,C}_summary.tsv` (no refit; design matrix rebuilt via patsy `design_info`), with `order_mode="average"` to plot the mean across taxonomic orders. New CLI: `--replay-recall <dir> [--replay-order-mode reference|average]` short-circuits `main()` (no NCBI/study scan). `--study-output`/`--ncbi-db` are now only required outside replay mode.
- **Recall-gap diagnostic** (`deployment/model_evaluation/analysis_scripts/diagnose_recall_gap.py`) — file-based (no lineage/network) per-`(dataset, taxid)` bucketing of where input taxa are lost: `absent_classification`, `classified_no_assembly`, `assembly_no_coverage`, `assembly_zero_reads`, `assembly_with_reads`. Writes `recall_gap_per_taxid.tsv`, `recall_gap_per_dataset.tsv`, `recall_gap_summary.tsv` and `recall_gap_buckets.png` (overall shares + stacked shares by mutation-rate bin). CLI: `--study-output`, `--output-dir`, `--limit`, `--no-plot`.
- **Persistent feature importances** (`metagenomics_utils/overlap_manager/om_models.py`) — composition models write `models/composition_feature_importances.tsv` (sorted series from tree `feature_importances_` / LR `|coef_|`, names resolved via `feature_names_in_` / preprocessor output names) from `eval_and_plot()` → `save_feature_importances()` (`om_models.py:2403,2437-2475`); recall models write `models/recall_feature_importances.tsv` from `evaluate_models()` (`models.py:478-479`) → `RecallModeller.save_feature_importances()` (`om_models.py:718-728`), aggregated as the mean of `feature_importances_` across `MultiOutputRegressor` estimators (`om_models.py:705-717`) or single-estimator values for `direct` / `direct_xgb` (`om_models.py:981-988,1144-1151`). Backends with no native importances (`gp_clf`, MLP `monn_optimized`) log and skip the TSV.

### Fixed

- **`collect_recall_data()` silent order-resolution bug** (`analysis_data_extractor.py:337`) — replaced `ncbi_wrapper.get_lineage(tid).get('order', 'unclassified')` (returns a list → `AttributeError` silently caught by bare `except Exception: pass`, defaulting all taxids to `unclassified`) with `ncbi_wrapper.get_level(tid, 'order')`; removed bare `except`. All 40 viral taxids now resolve to 15 named orders via local `taxa.db`.
- **`taxid_best_count` removed from mixed model formulas** — column was constant (=1) across all TP rows, causing `LinAlgError: Singular matrix` in `MixedLM`. Dropped from count and relindex formulas.
- **`predict_composition_stop_traversal`: missing taxonomy features default to 0.0** — was HTTP 422 when request omitted taxonomy columns
- **`predict_televir_clustering_threshold`: `taxon_hits` defaults to 12 zeros** — was `[]` → `KeyError: 'Baculoviridae'`
- **`predict_recall_cutoff_from_table`: `tax_level` column forwarded to transformer** — was `KeyError: 'order'` in `node_composition_with_stats`
- **`ClusteringPipeline._scale`/`predict`/`predict_proba`: backward compat for old pickles** — pickles with `model`/`scaler` attrs (instead of `classifier_`/`scaler_`) now load and predict correctly
- **`RecallModeller.model_summary` crash for `monn_optimized`** (`om_models.py`) — removed the legacy `feature_importances` call (`monn_optimized` MLP has no `feature_importances_`), which also dropped the unused `recall_model_analysis_results_feature_importances.tsv`; importances now persist via `recall_feature_importances.tsv` instead

### Changed

- **`ml_api` build instructions** — replaced `docker compose up ml_app` (no compose file exists) with `docker build -t ml_api . && docker run -p 8000:8000`
- **`plot_tp_diagnostics()` back-transform** — uses `result._back_transform` (expit for logit, expm1 for log1p) instead of hard-coded `np.expm1`, enabling correct diagnostic plots for the logit-transformed `taxid_relindex` target.
- **`process_dataset()` return type** — 5-tuple `(per_dataset, per_classifier, tp_hit_data, classifier_hits, recall_records)`; skip returns emit 5 `None`s.
- **Recall models run outside `tp_data_records` guard** — GEE models process recall data unconditionally (recall records are collected from input TSVs, independent of TP hit data).

- **`FixedCountModeller` baseline** (`deployment/model_evaluation/compare_sort_strategies.py:144`) — rule-based recall model that keeps leaves until N unique `best_match_taxid` values are covered after strategy-based sorting. No training required. Factory accepts any `fixed_N` model type (e.g. `fixed_12taxids`, `fixed_5`).
- **Standardized recall metric** in sort-strategy comparison — `max_possible_recall` (recall on all leaves, no cutoff) and `standardized_recall` (actual / max, clipped to [0,1]) added to per-dataset records, summary aggregation, printed pivot tables, and a new faceted boxplot `comparison_standardized_recall.png`.
- **Target-percentile vs actual-recall scatter plot** (`comparison_percentile_vs_recall.png`) — 2×2 subplots faceted by sort strategy, raw scatter points per (model, dataset) with mean ± std errorbar overlay per model type, plus y=x reference line.
- **Dedicated output subdirectory** — comparison results now saved to `{analysis_output}/sort_comparison/` (separate from `models/`).

### Fixed

- **Model name parsing in `_create_modeller`** — replaced naive `split('_')[1]` with `re.match(r'fixed_(\d+)')` to correctly extract the taxid count from names like `fixed_12taxids` (was raising `ValueError` on `int('12taxids')`).
- **`FixedCountModeller.predict_cutoff()` positional counter** — replaced `iterrows()` index label (DataFrame index, not a row position) with `enumerate()` for correct percentile calculation; added row filtering (`is_trash == False` and `best_match_is_best == True`) so only valid best-match taxids count toward the N-taxid target, matching the recall computation in `_compute_actual_recall`.

- **`--composition_model_interface` CLI argument** (`deployment/model_evaluation/evaluate.py:83`) — selects composition model variant: `xgb` (default), `xgb_optimized`, `rf`, `gb`, `lr`
- **`composition_model_interface` config field** (`deployment/model_evaluation/config.py:42`) — wired into `EvaluatorConfig`, `from_args()`, `from_dict()`
- **`BaseCompositionModeller` ABC** (`metagenomics_utils/overlap_manager/om_models.py:2140`) — defines shared API (`fit`, `predict_proba`, `predict`, `save_model`, `load_model`, `evaluate_model`, `eval_and_plot`); provides `_pos_weight()`, `_make_column_transformer()`, `_get_classifier()` helpers; `plot_eval()`, `shap_eval_plot()`, `shap_interaction_plot()` moved from old class
- **5 composition model implementations** (`metagenomics_utils/overlap_manager/om_models.py:2340`):
  - `XGBCompositionModeller` (`xgb`) — 300 trees, max_depth=6, sklearn Pipeline + ColumnTransformer
  - `OptunaXGBCompositionModeller` (`xgb_optimized`) — wraps existing `ClusteringPipeline` with Optuna 50-trial CV
  - `RFCompositionModeller` (`rf`) — 300 trees, max_depth=12, balanced class_weight
  - `GBCompositionModeller` (`gb`) — 300 trees, max_depth=5, lr=0.1, subsample=0.8
  - `LRCompositionModeller` (`lr`) — LogisticRegression C=1.0, balanced, stats-only via `remainder='drop'`
- **`_init_composition_modeller()` factory** in `ModelTrainer` (`deployment/model_evaluation/models.py:283`) — dispatches to the correct variant based on config

- **`POST /predict_composition_stop_traversal` endpoint** (`deployment/ml_api/app.py`) — new ML API endpoint that loads the composition dict-bundle, validates input features against stored `feature_names`, runs `pipeline.predict()` / `pipeline.predict_proba()`, and returns `stop_traversal` boolean + probability
- **`CompositionStopTraversalRequest` / `CompositionStopTraversalResult` schemas** (`deployment/ml_api/validation/schemas.py`) — request accepts `features: Dict[str, float]`, response returns `stop_traversal`, `probability`, `confidence_score`
- **`"composition"` to `PROJECT_MODELS`** and `ModelFile.project_files` (`deployment/ml_api/config.py`) — composition model is now cacheable and warm-loadable alongside recall variants and televir
- **`predict_composition_stop_traversal()` client method** (`deployment/ml_api_client/client.py`) and CLI subcommand `predict-composition-stop` (`deployment/ml_api_client/cli.py`) — wraps the new endpoint
- **`ml_api/README.md` documentation** — updated endpoints table (removed stale entries, added `predict_recall_cutoff_from_table` and `predict_composition_stop_traversal`), added model types table, corrected reload and curl examples
- **`ml_api_client/README.md` documentation** — added composition-stop Python example, JSON input format, and workflow step

### Removed

- **`CompositionModeller` class** (`metagenomics_utils/overlap_manager/om_models.py`) — monolithic class removed; replaced by `BaseCompositionModeller` ABC + 5 implementations

### Changed

- **`ModelTrainer.train_models()`** (`deployment/model_evaluation/models.py`) — now calls `_init_composition_modeller()` + `train_test_split` + `fit()` instead of `CompositionModeller(training_df).train_model()`
- **`BaseCompositionModeller.save_model()` / `load_model()`** (`metagenomics_utils/overlap_manager/om_models.py:2189`) — now writes/reads a dict bundle (`model_type`, `pipeline`, `feature_names`) instead of a flat pipeline dump; `load_model` still accepts legacy flat pipelines for backward compatibility
- **`traversal_with_prediction()` and `predict_data_set_clades_composition()` type hints** (`metagenomics_utils/overlap_manager/om_models.py`) — parameter type changed from `CompositionModeller` to `BaseCompositionModeller`
- **`TrainedModels.composition_modeller` type hint** (`deployment/model_evaluation/models.py:77`) — `Optional[BaseCompositionModeller]`
- **`analyze_samples.py` and `study_deploy.py`** — updated to `XGBCompositionModeller()` with no mock DataFrame; `study_deploy.py` uses `train_test_split` + `fit()` + `eval_and_plot()` pattern
- **`models.py` docstrings** — updated from `CompositionModeller` to `BaseCompositionModeller + 5 variants`
- **`composition_comparison_outputs/README.md`** — `CompositionModeller` reference → `BaseCompositionModeller`
- **README.md** — modules table, composition models section (5-variant table), arguments table (`--composition_model_interface`) updated

### Fixed

- **`predict_data_set_clades_composition()`** — no longer accesses `.pipeline.predict_proba()` directly; calls `.predict_proba()` on the ABC, making it compatible with all variants

### Removed

- **Legacy `GET /predict_recall_cutoff` endpoint** — removed from `app.py`; the only recall endpoint is now `POST /predict_recall_cutoff_from_table`
- **Legacy `POST /predict/{model_type}` generic endpoint** — removed from `app.py`
- **`PredictRequest`/`PredictResponse` schemas** — removed from `app.py` (no longer needed after generic predict deletion)
- **`TAXON_ORDER` and `RecallCutoffRequest` schemas** — removed from `validation/schemas.py` (only used by the deleted legacy endpoint)
- **`"recall"` from `PROJECT_MODELS` and `ModelFile.project_files`** — removed from `config.py` (all recall variants are now addressed by `recall_{variant}` keys via `RECALL_MODEL_VARIANTS`)
- **Old data files** — deleted `recall_results_cache.parquet`, `taxids_to_use_cache.parquet`, and `models/recall_gp_clf_pipeline.pkl` (flat-format bundle, replaced by dict-bundle format)
- **Dead `"recall"` branch in `registry.py::all_model_keys()`** — simplified to iterate `PROJECT_MODELS` directly

### Changed

- **`/reload` and `/reload/{model_type}`** — updated to use `all_model_keys()` instead of `PROJECT_MODELS` for variant-aware cache management

- **`RecallFeatureTransformer`** — new sklearn `TransformerMixin`/`BaseEstimator` in `deployment/model_evaluation/features.py` that learns reference taxa from `taxids_to_use` and collapses raw m_stats matrices into single-row feature+target vectors, replacing the standalone `predict_recall_cutoff_vars` feature extraction

- **`xgb_multioutput()` function** in `metagenomics_utils/overlap_manager/om_models.py` — plain XGBoost multi-output regressor (`MultiOutputRegressor(XGBRegressor(n_estimators=100))`), registered as `'xgb'` in `InjectModellerInterface.model_map` (was previously falling through to RandomForest)

- **`DirectXGBRecallModeller`** class in `metagenomics_utils/overlap_manager/om_models.py` — direct fraction regression with `XGBRegressor(n_estimators=200)` and asymmetric sample weights (3:1 under:over penalty)

- **`direct_xgb` model interface** in `deployment/model_evaluation/models.py` — `ModelTrainer` routes `'direct_xgb'` to `DirectXGBRecallModeller`

- **`composition_model_comparison.py`** — experimental comparison script for the clade-composition (`stop_traversal`) prediction task, analogous to `last_tp_division_prediction_second.py`; loads cached training data, replicates production preprocessing, trains and evaluates multiple classifiers (RandomForest, GradientBoosting, LogisticRegression, XGBoost, LightGBM) side-by-side; outputs metrics table, ROC/PR curves, confusion matrices, feature importance, and training-time comparison to `composition_comparison_outputs/`

- **`composition_comparison_outputs/README.md`** — documents pipeline, input data, algorithms compared, results summary, and output file descriptions for the composition model comparison

- **`last_tp_division_outputs/README.md`** — documents all models (6 Baseline GP kernels, Hurdle, RF, XGBoost, NGBoost, GPCLFThreshold, DirectXGB, DirectRF, GP-DirectXGB), decision approaches (CLF/Likelihood/Direct), pipeline steps, input data, results summary with τ=1.00 metrics and cross-τ tradeoff, and output file descriptions

### Changed

- **`data_set_divide` default 5 → 16** across config and CLI — `EvaluatorConfig.data_set_divide` default in `config.py` and `--data_set_divide` argparse default in `evaluate.py` changed from 5 to 16; `gp_clf` mode no longer overrides `data_set_divide` to 20, now respects the config default

- **`composition_model_comparison.py` — ROC axes swapped** — TPR now on x-axis, FPR on y-axis; axis labels updated accordingly

- **`composition_model_comparison.py` — optuna import crash fixed** — moved `import optuna` to the model-availability check so that XGBoost+Optuna is gracefully skipped when optuna is unimportable (e.g. missing `_sqlite3`), rather than crashing mid-run

- **Recall model training pipeline — feature preprocessing moved into the model class**:
  - `metagenomics_utils/overlap_manager/om_models.py`: `RecallModeller`, `CutoffRecallModeller`, and `GPCLFRecallModeller` now accept either `recall_training_results` (legacy, for backward compat) or omit it for the new transformer-based path; added `fit(m_stats_matrices, taxids_to_use)` method; `save_model`/`load_model` include the transformer when available; `predict_cutoff` and `predict` handle both raw m_stats and processed inputs
  - `cut_off_recall_prediction` simplified — passes raw m_stats directly to `modeller.predict_cutoff()`; removed internal `predict_recall_cutoff_vars` call
  - `predict_recall_cutoff_vars` now emits a `DeprecationWarning` pointing to `RecallFeatureTransformer`
  - `deployment/model_evaluation/models.py`: `run_data_retrieval` collects raw recall matrices alongside processed features; `train_models` calls new `fit()` API when computing fresh data, falls back to `train_model()` for cached data
  - `deployment/model_evaluation/__init__.py`: exports `RecallFeatureTransformer`
- **Analysis scripts updated for transformer-based API**:
  - `deployment/analysis/analyze_samples.py`: removed local `predict_recall_cutoff_vars`; `_load_recall_modeller` constructs with `recall_training_results=None`; inference passes raw m_stats to `predict()`/`predict_cutoff()` with fallback for legacy models via `_extract_legacy_features()`
  - `deployment/ml_api/train_recall.py`: rewritten to accept CLI args and collect raw m_stats matrices via `OverlapManager`; uses `GPCLFRecallModeller.fit()` instead of `train_model()`

- **Terminology: `trash` → `spurious`** across output-facing code and documentation:
  - `metagenomics_utils/overlap_manager/om_models.py`: renamed `get_trash_composition()` → `get_spurious_composition()`
  - `deployment/model_evaluation/metrics.py`: renamed `compute_trash_hit_stats()` → `compute_spurious_hit_stats()`; output columns `trash_hit_count`/`trash_hit_reads_mapped` → `spurious_hit_count`/`spurious_hit_reads_mapped`
  - `deployment/model_evaluation/evaluate.py`: renamed `analyze_trash_hit_distribution()` → `analyze_spurious_hit_distribution()`; output filenames and plot labels updated
  - `deployment/model_evaluation/visualization.py`: renamed `plot_trash_heatmap()` → `plot_spurious_heatmap()`; plot title and filename updated
  - `deployment/model_evaluation/result_models.py`: `DatasetResult.trash_composition` field → `spurious_composition`; `CrossHitMetrics.trash_hit_counts_per_class` → `spurious_hit_counts_per_class`; JSON keys and TSV filenames updated
  - `deployment/model_evaluation/batch_evaluator.py`, `dataset_processor.py`, `models.py`: all variable/field references updated
  - `deployment/analysis/study_deploy.py`: updated import and call site
  - Internal `is_trash` DataFrame column name retained for backward compatibility

- **Output format: added agent-parseable JSON**:
  - Added `BatchEvaluationResult.write_agent_output(filepath)` in `result_models.py`
  - Produces `evaluation_results_agent.json` with aggregate statistics (mean/median/std/quartiles for precision, recall, cross-hit metrics, probability metrics) alongside per-dataset records
  - Integrated into `BatchEvaluator.save_results()`

- **Consistent column naming in TSV output**:
  | Old name | New name |
  |---|---|
  | `overall_precision_raw` | `precision_best_match` |
  | `fuzzy_precision_raw` | `precision_fuzzy` |
  | `fuzzy_precision_cov_filtered` | `precision_fuzzy_cov_filtered` |
  | `clade_precision_full` | `precision_clade_full` |
  | `clade_precision_post` | `precision_clade_post_cleanup` |
  | `clade_precision_fixed` | `precision_clade_fixed` |
  | `recall_raw` | `recall_baseline` |
  | `recall_cov_filtered` | `recall_baseline_cov_filtered` |
  | `clade_recall` | `recall_clade_pre_cleanup` |
  | `clade_recall_clean` | `recall_clade_post_cleanup` |
  | `recall_filtered_leaves` | `recall_after_recall_filter` |
  | `recall_fixed_filter` | `recall_fixed_max_12` |
  - All downstream plot code in `visualization.py`, `batch_evaluator.save_summary_statistics()`, and `result_models.get_summary_stats()` updated accordingly

### Added

- **`RecallModeller.evaluate_prediction(X_raw, target_recall)`** (`metagenomics_utils/overlap_manager/om_models.py:685`) — new method that compares model predictions against ground truth targets after `RecallFeatureTransformer.transform()`; returns `last_best_match_relindex` for all types; per-division modellers additionally get `per_division_recall_errors` (dict) and `per_division_recall_rmse`; cutoff modellers get `predicted_k_min`, `actual_k_min`, and `cutoff_error`
- **`cut_off_recall_prediction()` evaluation wiring** (`metagenomics_utils/overlap_manager/om_models.py:1712`) — now calls `modeller.evaluate_prediction()` and merges results into the returned metrics dict
- **`RecallMetrics.recall_metrics` field** (`deployment/model_evaluation/result_models.py:69`) — new `dict` field storing per-dataset recall evaluation metrics alongside existing scalar recall values
- **metrics storage in `dataset_processor.py:410`** — stores the full `metrics_dict` as `result.recall.recall_metrics` after the recall filter step
- **summary_results flattening** (`deployment/model_evaluation/batch_evaluator.py:250-256`) — scalar metrics flattened into `recall_metric_*` columns; `per_division_recall_errors` dict flattened into `recall_metric_error_index_recall_*` columns for direct plotting
- **5 recall modeller evaluation plots** (`deployment/model_evaluation/visualization.py:469-541`):
  - `plot_recall_error_boxplot` — boxplot of pred − true error per division index (with zero line)
  - `plot_recall_rmse_distribution` — histogram + KDE of per-division RMSE
  - `plot_last_best_match_vs_rmse` — scatter of relindex vs RMSE colored by `recall_after_recall_filter`
  - `plot_cutoff_error_histogram` — histogram of `predicted_k_min − actual_k_min`
  - `plot_cutoff_confusion_matrix` — heatmap of predicted vs actual k_min
   - All wired into `ResultVisualizer.plot_all()`, self-guarding on column existence

### Changed

- **`predict_recall_cutoff_from_table`: model lookup uses full composite key** (`app.py`) — `request.model` is used directly as the cache key instead of constructing one from `request.tax_level` + category + variant. Column validation checks `transformer.tax_level` exists in the input DataFrame rather than comparing against bundle metadata.

### Removed

- **`tax_level` from `RecallCutoffFromTableRequest`** (`schemas.py`) — request no longer accepts `tax_level`; `model` field now expects the full composite key (e.g. `"order_recall_gp_clf"`) from `GET /models`.
- **`tax_level` parameter from `MLAPIClient.predict_recall_cutoff()`** (`client.py`) — `model` parameter expects the full composite key; `tax_level` is no longer sent to the API.
