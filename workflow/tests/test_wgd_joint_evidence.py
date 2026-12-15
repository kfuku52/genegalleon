"""Concordance tests use invented species and no real branch identifiers."""

from copy import deepcopy

import pytest

from workflow.support.wgd_joint_evidence import joint_evidence


@pytest.fixture
def example():
    from nwkit.util import read_tree
    from nwkit.wgd_count import _count_tree

    tree = read_tree("(((A:1,B:1):1,C:2):1,D:3);", "auto", True)
    design, nodes, _ = _count_tree(tree)
    model = dict(tip_names=list(design.tip_names), species_event_ids=design.clade_ids,
                 branch_ids=design.branch_ids, branch_rate_groups=[0] * len(design.parents),
                 species_tree=dict(parents=design.parents, lengths=design.lengths))
    a, b, c, d = design.tip_nodes
    sister = design.parents[a]
    parent = design.parents[c]
    clades = design.clade_ids
    records, events = [], []
    for i in (parent, sister, c):
        event = dict(species_event_id=clades[i], branch_id=design.branch_ids[i],
                     retention=.1, event_fraction=.5, removal_delta_marginal_aic=7.)
        events.append(event)
        records.append(dict(species_event_id=clades[i], branch_id=design.branch_ids[i],
                            joint_selected="True", joint_retention="0.1", joint_event_fraction="0.5",
                            joint_removal_delta_marginal_aic="7"))
    model["joint_selection"] = dict(events=events, fit=dict(state_converged=True, nuisance_bound_reached=False))
    votes = [dict(species_event_id=clades[i], num_eligible_families=1000, tree_support="tree_score_supported",
                  duplication_score=.1) for i in (sister, parent)]
    cross = {clades[i]: dict(supported=i == parent, observable=True) for i in (parent, sister)}
    return dict(tree=tree, model=model, table=records[::-1], tree_rows=votes, cross=cross, strict_cross=True,
                anchors=[], summaries={}, positions={}, opportunity={clades[c]: {"C"}})


def test_evidence_keeps_singleton_clades_and_distinguishes_missing(example):
    def statuses():
        return {r["descendant_taxa"]: r["assessment"] for r in joint_evidence(**example)}

    assert statuses() == {"A,B,C": "supported", "A,B": "conflicting", "C": "conflicting"}
    example["opportunity"] = {}
    assert statuses()["C"] == "candidate"
    example["strict_cross"] = False
    assert set(statuses().values()) == {"candidate"}
    example["tree_rows"][0]["num_eligible_families"] = 0
    assert all(r["tree_vote"] == "unavailable" for r in joint_evidence(**example) if r["descendant_taxa"] == "A,B")
    example["model"]["joint_selection"]["events"] = []
    example["table"] = []
    assert joint_evidence(**example) == []


def test_coverage_must_span_daughter_groups_and_exclude_tandems(example):
    example["cross"] = {}
    example["min_blocks"] = 1
    example["min_coverage"] = .2
    key = example["model"]["joint_selection"]["events"][0]["species_event_id"]
    for species in ("A", "B", "C"):
        example["summaries"][species] = {"num_annotated_loci": 5}
        for i in (1, 2):
            example["positions"][species + str(i)] = dict(species=species, locus_id=str(i), seqid=str(i),
                                                         start=10, end=50, rank=i)
        example["anchors"].append(dict(species=species, species_event_id=key, block_id="one",
                                       gene_a=species + "1", gene_b=species + "2",
                                       ks_status="ok", placement_status="interval_supported", ks=.3))

    def parent():
        return next(row for row in joint_evidence(**example) if row["species_event_id"] == key)

    assert parent()["assessment"] == "supported"
    example["positions"]["C2"].update(seqid="1", start=70, end=90)
    assert parent()["assessment"] == "candidate"
    assert parent()["self_support_species"] == "A,B"
    example["anchors"][-1]["ks_status"] = "not_sampled"
    assert next(row for row in joint_evidence(**example) if row["descendant_taxa"] == "C")["self_ks"] == "sampling_limited"


def test_reject_stale_or_inconsistent_joint_input(example):
    for patch in ({"joint_selected": "False"}, {"joint_retention": ".15"}, {"branch_id": "9999"}):
        other = deepcopy(example["table"])
        other[0].update(patch)
        with pytest.raises(ValueError, match="Joint WGD"):
            joint_evidence(**{**example, "table": other})
    with pytest.raises(ValueError, match="missing"):
        joint_evidence(**{**example, "table": example["table"][:-1]})
    with pytest.raises(ValueError, match="duplicate|differs"):
        joint_evidence(**{**example, "table": example["table"] * 2})


def test_event_identity_and_null_tails_are_checked_against_model(example):
    selection = example["model"]["joint_selection"]
    rows = [dict(species_event_id=e["species_event_id"], branch_id=e["branch_id"], exceedances=1, tail_probability=.5)
            for e in selection["events"]]
    selection["null_search"] = dict(draws=3, maximum_removal_delta_marginal_aic=[0., 1., 7.], branches=rows)
    assert {row["null_max_tail"] for row in joint_evidence(**example)} == {.5}
    rows[0]["tail_probability"] = .25
    with pytest.raises(ValueError, match="null tail"):
        joint_evidence(**example)
    del selection["null_search"]
    selection["events"][0]["branch_id"] = example["table"][-1]["branch_id"] = 9999
    with pytest.raises(ValueError, match="model clade"):
        joint_evidence(**example)


@pytest.mark.parametrize("field,value", [("state_converged", False), ("nuisance_bound_reached", True)])
def test_unreliable_joint_fit_cannot_report_structural_confirmation(example, field, value):
    example["model"]["joint_selection"]["fit"][field] = value
    assert {row["assessment"] for row in joint_evidence(**example)} == {"unresolved"}
