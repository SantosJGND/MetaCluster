"""Tests for NCBITaxonomistWrapper.same_species (species-name / ancestor rule)."""

import numpy as np

from metagenomics_utils.ncbi_tools import NCBITaxonomistWrapper


def _wrapper(levels):
    w = NCBITaxonomistWrapper(db=None)
    w.lineages = levels
    return w


def _species(name, taxid=100, level=1):
    return {"species": {"name": name, "taxid": taxid, "level": level}}


def test_exact_taxid_is_same_species():
    w = _wrapper({1: _species("A")})
    assert w.same_species(1, 1) is True


def test_same_species_name():
    w = _wrapper({1: _species("A", taxid=100), 2: _species("A", taxid=200)})
    assert w.same_species(1, 2) is True


def test_different_species_same_genus():
    w = _wrapper({1: _species("A", taxid=100), 2: _species("B", taxid=200)})
    assert w.same_species(1, 2) is False


def test_subgenus_divergence_is_not_same_species():
    w = _wrapper(
        {
            1: _species("A", taxid=100),
            2: {
                "genus": {"name": "G", "taxid": 10, "level": 3},
                "subgenus": {"name": "S2", "taxid": 11, "level": 2},
            },
        }
    )
    assert w.same_species(1, 2) is False


def test_input_species_ancestor_of_no_rank_assembly():
    w = _wrapper(
        {
            1: _species("A", taxid=100),
            2: {
                "genus": {"name": "G", "taxid": 10, "level": 3},
                "no rank": {"name": "A", "taxid": 100, "level": 2},
            },
        }
    )
    assert w.same_species(1, 2) is True


def test_no_species_and_no_ancestor_is_not_same_species():
    w = _wrapper(
        {
            1: _species("A", taxid=100),
            2: {"genus": {"name": "G", "taxid": 10, "level": 2}},
        }
    )
    assert w.same_species(1, 2) is False


def test_serotype_under_same_species():
    w = _wrapper(
        {
            1: _species("A", taxid=100),
            2: {
                "species": {"name": "A", "taxid": 100, "level": 2},
                "serotype": {"name": "X", "taxid": 300, "level": 1},
            },
        }
    )
    assert w.same_species(1, 2) is True


def test_missing_taxids_are_not_same_species():
    w = _wrapper({1: _species("A")})
    assert w.same_species(None, 1) is False
    assert w.same_species(1, np.nan) is False


def test_input_without_species_rank_is_not_same_species():
    w = _wrapper(
        {
            1: {"genus": {"name": "G", "taxid": 10, "level": 2}},
            2: _species("A", taxid=100),
        }
    )
    assert w.same_species(1, 2) is False


def test_assembly_without_lineage_is_not_same_species():
    w = _wrapper({1: _species("A")})
    assert w.same_species(1, 999) is False
