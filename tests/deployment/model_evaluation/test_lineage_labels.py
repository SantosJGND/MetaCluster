"""Tests for taxonomic lineage labels (deepest shared standard rank) and duplicate-rank parsing."""

from __future__ import annotations

import json

import pytest

from metagenomics_utils.ncbi_tools import NCBITaxonomistWrapper


def _chain(root_to_tip):
    return list(root_to_tip)


VIRAL_ROOT = [
    (10239, "acellular root", "Viruses"),
    (2559587, "realm", "Riboviria"),
    (2732396, "kingdom", "Orthornavirae"),
]
ENTEROVIRUS_BASE = VIRAL_ROOT + [
    (2732408, "phylum", "Pisuviricota"),
    (2732506, "class", "Pisoniviricetes"),
    (464095, "order", "Picornavirales"),
    (12058, "family", "Picornaviridae"),
    (2946630, "subfamily", "Ensavirinae"),
    (12059, "genus", "Enterovirus"),
    (3428505, "species", "Enterovirus coxsackiepol"),
]
LASSA_BASE = VIRAL_ROOT + [
    (2737569, "phylum", "Negarnaviricota"),
    (2497571, "subphylum", "Polyploviricotina"),
    (3151693, "class", "Bunyaviricetes"),
    (3151839, "order", "Hareavirales"),
    (11617, "family", "Arenaviridae"),
    (1653394, "genus", "Mammarenavirus"),
]


def _wrapper_from_chains(chains):
    wrapper = NCBITaxonomistWrapper(db=None)
    output = "\n".join(
        json.dumps(
            {
                "query": taxid,
                "lineage": [
                    {"taxid": tid, "rank": rank, "name": name}
                    for tid, rank, name in reversed(chain)
                ],
            }
        )
        for taxid, chain in chains.items()
    )
    wrapper.lineages.update(wrapper.parse_lineages_output(output))
    wrapper.lineage_nodes.update(wrapper.parse_lineage_nodes(output))
    return wrapper


def _fixture_wrapper():
    chains = {
        12082: _chain(
            ENTEROVIRUS_BASE
            + [
                (138950, "no rank", "Enterovirus C"),
                (12080, "no rank", "Poliovirus 1"),
                (12082, "no rank", "Human poliovirus 1 strain Sabin"),
            ]
        ),
        138950: _chain(ENTEROVIRUS_BASE + [(138950, "no rank", "Enterovirus C")]),
        12059: _chain(ENTEROVIRUS_BASE[:-2] + [(12059, "genus", "Enterovirus")]),
        138951: _chain(
            ENTEROVIRUS_BASE[:-1]
            + [(3428506, "species", "Enterovirus deconjuncti"), (138951, "no rank", "Enterovirus D")]
        ),
        33757: _chain(
            ENTEROVIRUS_BASE[:-1]
            + [
                (3428500, "species", "Enterovirus alphacoxsackie"),
                (138948, "no rank", "Enterovirus A"),
                (33757, "no rank", "Coxsackievirus A2"),
            ]
        ),
        1002918: _chain(
            ENTEROVIRUS_BASE[:-2]
            + [
                (999991, "genus", "Sapelovirus"),
                (999992, "species", "Sapelovirus besimi"),
                (1002918, "no rank", "Sapelovirus B"),
            ]
        ),
        3052310: _chain(LASSA_BASE + [(3052310, "species", "Mammarenavirus lassaense")]),
        3052306: _chain(LASSA_BASE + [(3052306, "species", "Mammarenavirus gairoense")]),
        300180: _chain(
            LASSA_BASE[:-1] + [(999993, "genus", "Arenavirus"), (300180, "no rank", "Mopeia Lassa virus reassortant 29")]
        ),
        1219465: _chain(
            LASSA_BASE[:-2]
            + [
                (999994, "family", "Phenuiviridae"),
                (999995, "genus", "Bandavirus"),
                (1219465, "species", "Bandavirus amblyommae"),
            ]
        ),
    }
    return _wrapper_from_chains(chains)


def test_duplicate_no_rank_nodes_are_preserved_and_named_correctly():
    w = _fixture_wrapper()
    assert w.get_name(12082) == "Human poliovirus 1 strain Sabin"
    lineage = w.get_lineage(12082)
    assert [name for rank, name in lineage if rank == "no rank"][-3:] == [
        "Enterovirus C",
        "Poliovirus 1",
        "Human poliovirus 1 strain Sabin",
    ]
    assert w.get_level(12082, "species") == "Enterovirus coxsackiepol"
    assert w.same_species(12082, 138950) is True
    assert w.same_species(12082, 12059) is False


def test_labels_are_deepest_shared_standard_rank():
    w = _fixture_wrapper()
    assert w.compare_lineages_relative(12082, 138950)[1] == "species"
    assert w.compare_lineages_relative(12082, 12059)[1] == "genus"
    assert w.compare_lineages_relative(12082, 138951)[1] == "genus"
    assert w.compare_lineages_relative(12082, 33757)[1] == "genus"
    assert w.compare_lineages_relative(12082, 1002918)[1] == "family"
    assert w.compare_lineages_relative(3052310, 3052310)[1] == "species"
    assert w.compare_lineages_relative(3052310, 3052306)[1] == "genus"
    assert w.compare_lineages_relative(3052310, 300180)[1] == "family"
    assert w.compare_lineages_relative(3052310, 1219465)[1] == "order"


def test_scores_are_preserved():
    w = _fixture_wrapper()
    assert w.compare_lineages_relative(12082, 138950)[0] == pytest.approx(1.0)
    # Legacy rank-map score: first mismatch at species depth 10 of 11 entries -> (10-1)/11.
    assert w.compare_lineages_relative(12082, 12059)[0] == pytest.approx(9 / 11)
    assert w.compare_lineages_relative(3052310, 3052306)[0] == pytest.approx(0.9)


def test_legacy_manual_lineage_dict_still_labels():
    w = NCBITaxonomistWrapper(db=None)
    w.lineages = {
        1: {"genus": {"name": "G", "taxid": 10, "level": 1}, "species": {"name": "A", "taxid": 100, "level": 2}},
        2: {"genus": {"name": "G", "taxid": 10, "level": 1}, "species": {"name": "B", "taxid": 200, "level": 2}},
    }
    assert w.compare_lineages_relative(1, 2)[1] == "genus"
