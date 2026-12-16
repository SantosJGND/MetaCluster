"""Tests for explicit exclusion of completely unmapped viral taxa."""

from __future__ import annotations

from types import SimpleNamespace

import pandas as pd
import pytest

from metagenomics_utils.taxon_exclusions import (
    EXCLUDED_TAXIDS,
    filter_excluded_clade_results,
    filter_excluded_mstats,
    filter_input_taxids,
)


class TestExclusionHelpers:
    def test_excludes_both_taxids_and_preserves_others(self):
        df = pd.DataFrame({"taxid": [12082, "3052310", 10244, 3052310.0]})
        out = filter_input_taxids(df)
        assert out["taxid"].tolist() == [10244]
        assert set(out["taxid"]).isdisjoint(EXCLUDED_TAXIDS)

    def test_mstats_filters_on_best_match_taxid_not_assembly_taxid(self):
        df = pd.DataFrame(
            {
                "taxid": [12082, 3052310, 10244],
                "best_match_taxid": [12082, 3052310, 10244],
            }
        )
        out = filter_excluded_mstats(df)
        assert out["taxid"].tolist() == [10244]

    def test_clade_results_filter(self):
        df = pd.DataFrame({"node": ["a", "b", "c"], "best_taxid_match": [10244, 12082, 3052310]})
        out = filter_excluded_clade_results(df)
        assert out["node"].tolist() == ["a"]

    def test_get_m_stats_matrix_filters_excluded_best_match_rows(self, monkeypatch):
        import metagenomics_utils.overlap_manager.node_stats as ns

        m_stats = pd.DataFrame(
            {
                "taxid": [12082, 3052310, 10244],
                "best_match_taxid": [12082, 3052310, 10244],
                "coverage": [0.0, 0.0, 5.0],
            }
        )
        monkeypatch.setattr(ns, "_get_m_stats_paths", lambda *_: {})
        monkeypatch.setattr(ns, "_validate_m_stats_paths", lambda _: True)
        monkeypatch.setattr(
            ns,
            "_load_m_stats_inputs",
            lambda _: (pd.DataFrame({"taxid": [12082, 3052310, 10244]}), None, None, None),
        )
        monkeypatch.setattr(ns, "_resolve_assembly_classifications", lambda matched, _cls: matched)
        monkeypatch.setattr(ns, "_merge_matched_stats", lambda _m, _matched: m_stats)
        monkeypatch.setattr(ns, "_compute_best_matches", lambda df, *args, **kwargs: df)
        monkeypatch.setattr(ns, "_flag_cross_hits", lambda df, *args, **kwargs: df)
        monkeypatch.setattr(ns, "_finalize_m_stats", lambda df, _filter: df)

        out = ns.get_m_stats_matrix("ds", "/tmp", None, None)
        assert out["best_match_taxid"].tolist() == [10244]


class TestPipelineIntegration:
    def test_retrieve_simulation_input_filters_excluded_taxids(self, tmp_path):
        from deployment.model_evaluation.data_loader import retrieve_simulation_input

        ds_dir = tmp_path / "dataset_0001_plan" / "input"
        ds_dir.mkdir(parents=True)
        pd.DataFrame(
            {
                "sample": ["s", "s", "s"],
                "taxid": [12082, 10244, 3052310],
                "reads": [10, 100, 200],
                "mutation_rate": [0.1, 0.2, 0.3],
            }
        ).to_csv(ds_dir / "dataset_0001_plan.tsv", sep="\t", index=False)

        out = retrieve_simulation_input(str(tmp_path))
        assert out["taxid"].tolist() == [10244]

    def test_dataset_processor_load_data_filters_excluded_input(self, tmp_path, monkeypatch):
        from deployment.model_evaluation.dataset_processor import DatasetProcessor

        ds_dir = tmp_path / "ds1" / "input"
        ds_dir.mkdir(parents=True)
        (tmp_path / "ds1" / "clustering").mkdir()
        pd.DataFrame(
            {
                "sample": ["s", "s"],
                "taxid": [12082, 10244],
                "reads": [10, 100],
                "mutation_rate": [0.1, 0.2],
            }
        ).to_csv(ds_dir / "ds1.tsv", sep="\t", index=False)

        class _FakeOM:
            m_stats_matrix = pd.DataFrame({"x": [1]})

        import deployment.model_evaluation.dataset_processor as dp

        monkeypatch.setattr(dp, "OverlapManager", lambda _path: _FakeOM())
        monkeypatch.setattr(dp, "resolve_species_truth_taxids", lambda df: df)

        processor = DatasetProcessor.__new__(DatasetProcessor)
        processor.config = SimpleNamespace(study_output_filepath=str(tmp_path))
        processor.input_tax_df = pd.DataFrame(columns=["taxid"])
        _, input_summary = processor._load_data("ds1")
        assert input_summary["taxid"].tolist() == [10244]

    def test_training_cross_hit_analyzer_filters_input(self, tmp_path, monkeypatch):
        from deployment.model_evaluation.models import TrainingCrossHitAnalyzer

        ds_dir = tmp_path / "ds1" / "input"
        ds_dir.mkdir(parents=True)
        pd.DataFrame(
            {
                "sample": ["s", "s"],
                "taxid": [12082, 10244],
                "reads": [10, 100],
                "mutation_rate": [0.1, 0.2],
            }
        ).to_csv(ds_dir / "ds1.tsv", sep="\t", index=False)

        class _FakeOM:
            m_stats_matrix = pd.DataFrame({"x": [1]})

        import deployment.model_evaluation.models as models_mod

        monkeypatch.setattr("metagenomics_utils.overlap_manager.OverlapManager", lambda _path: _FakeOM())
        monkeypatch.setattr(models_mod, "resolve_species_truth_taxids", lambda df: df)
        analyzer = TrainingCrossHitAnalyzer(
            config=SimpleNamespace(study_output_filepath=str(tmp_path)),
            ncbi_wrapper=None,
            input_tax_df=pd.DataFrame(columns=["taxid"]),
            taxids_to_use=pd.DataFrame(),
        )
        analyzer._compute_cross_hit_metrics = lambda _om, result: result
        result = analyzer._process_dataset("ds1")
        assert result.input_df["taxid"].tolist() == [10244]

    def test_clade_precision_and_recall_exclude_excluded_taxids(self):
        from deployment.model_evaluation.metrics import compute_clade_recall
        from metagenomics_utils.overlap_manager.om_models import calculate_clade_precision

        input_summary = pd.DataFrame({"taxid": [10244, 12082, 3052310]})
        results_df = pd.DataFrame(
            {"node": ["n1", "n2", "n3"], "best_taxid_match": [10244, 12082, 3052310]}
        )
        assert calculate_clade_precision(results_df, input_summary) == 1.0
        assert compute_clade_recall(results_df, input_summary) == 1.0

        only_excluded = pd.DataFrame({"node": ["n2"], "best_taxid_match": [12082]})
        assert calculate_clade_precision(only_excluded, input_summary) == 0.0
        assert compute_clade_recall(only_excluded, input_summary) == 0.0

    def test_cache_key_changes_with_excluded_taxids(self, monkeypatch):
        import deployment.model_evaluation.models as models_mod

        trainer = models_mod.ModelTrainer.__new__(models_mod.ModelTrainer)
        trainer.config = SimpleNamespace(
            tax_level="order",
            data_set_divide=16,
            recall_sort_strategy="reads",
            holdout_proportion=0.3,
        )
        trainer.taxids_to_use = pd.DataFrame({"order": ["Picornavirales", "Hareavirales"]})

        monkeypatch.setattr(models_mod, "EXCLUDED_TAXIDS", frozenset({12082}))
        key_one = trainer._compute_cache_key()
        monkeypatch.setattr(models_mod, "EXCLUDED_TAXIDS", frozenset({3052310}))
        key_two = trainer._compute_cache_key()
        assert key_one != key_two
