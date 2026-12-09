import pandas as pd

from deployment.model_evaluation.data_loader import expand_input_data
from metagenomics_utils.ncbi_tools import resolve_tax_class
from metagenomics_utils.overlap_manager.node_stats import dataframe_update_with_lineage


class _FakeWrapper:
    def __init__(self, levels):
        self.levels = levels

    def get_level(self, taxid, level):
        return self.levels.get(int(taxid), {}).get(level)


def test_resolve_tax_class_prefers_order():
    assert resolve_tax_class("Articulavirales", "Orthomyxoviridae") == "Articulavirales"


def test_resolve_tax_class_falls_back_to_family():
    assert resolve_tax_class(None, "Peduoviridae") == "Peduoviridae"
    assert resolve_tax_class("unclassified", "Peduoviridae") == "Peduoviridae"


def test_resolve_tax_class_unclassified_when_both_missing():
    assert resolve_tax_class(None, None) == "unclassified"
    assert resolve_tax_class("unclassified", "unclassified") == "unclassified"


def test_dataframe_update_with_lineage_adds_tax_class():
    wrapper = _FakeWrapper(
        {
            1: {"order": "Articulavirales", "family": "Orthomyxoviridae", "genus": "Alphainfluenzavirus"},
            2: {"order": None, "family": "Peduoviridae", "genus": "Peduovirus"},
            3: {"order": None, "family": None, "genus": None},
        }
    )
    df = pd.DataFrame({"taxid": [1, 2, 3]})

    out = dataframe_update_with_lineage(df, wrapper)

    assert out["tax_class"].tolist() == ["Articulavirales", "Peduoviridae", "unclassified"]
    assert out["order"].tolist() == ["Articulavirales", "unclassified", "unclassified"]


def test_expand_input_data_adds_tax_class_and_sentinel():
    wrapper = _FakeWrapper(
        {
            1: {"order": "Articulavirales", "family": "Orthomyxoviridae", "genus": "Alphainfluenzavirus"},
            2: {"order": None, "family": "Peduoviridae", "genus": "Peduovirus"},
        }
    )
    all_input = pd.DataFrame({"taxid": [1, 2]})
    plan = pd.DataFrame(
        {"taxid": [1, 2], "description": ["a", "b"], "lineage": ["x", "y"]}
    )

    out = expand_input_data(all_input, wrapper, plan)
    by_taxid = out.set_index("taxid")["tax_class"].to_dict()

    assert by_taxid[1] == "Articulavirales"
    assert by_taxid[2] == "Peduoviridae"
    assert by_taxid[0] == "unclassified"
