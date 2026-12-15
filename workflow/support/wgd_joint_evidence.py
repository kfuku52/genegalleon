"""Compare a joint count selection with branch-specific structural evidence."""

import csv
import math

try:
    from wgd_evidence import summarize_events
except ImportError:
    from .wgd_evidence import summarize_events

FIELDS = ("species_event_id", "branch_id", "descendant_taxa", "event_fraction", "retention",
          "removal_delta_marginal_aic", "null_max_tail", "self_ks", "self_support_species",
          "self_observable_species", "tree_vote", "duplication_score", "cross_synteny",
          "parent_branch_id", "parent_structural_support", "assessment", "reason")


def _events(model, table):
    """Match clade keys, not row order, traversal indices or display numbers."""
    branch_ids = dict(zip(model["species_event_ids"], model["branch_ids"], strict=True))
    if len(set(branch_ids.values())) != len(branch_ids):
        raise ValueError("Duplicate joint WGD branch identifiers")
    selected = {}
    for event in model["joint_selection"]["events"]:
        key = event["species_event_id"]
        if key in selected:
            raise ValueError("Duplicate joint WGD clade")
        if event["branch_id"] != branch_ids.get(key):
            raise ValueError("Joint WGD branch does not match its model clade")
        selected[key] = event
    observed = set()
    for record in table:
        key = record["species_event_id"]
        flag = str(record["joint_selected"]).lower()
        if key in observed or flag not in {"true", "false"} or (flag == "true") != (key in selected):
            raise ValueError("Joint WGD selection differs between model and count table")
        observed.add(key)
        if key in selected:
            event = selected[key]
            if int(record["branch_id"]) != event["branch_id"]:
                raise ValueError("Joint WGD branch identifiers disagree")
            for source in ("retention", "event_fraction", "removal_delta_marginal_aic"):
                value = event[source]
                if (not math.isfinite(value) or not math.isclose(value, float(record["joint_" + source]), rel_tol=1e-9)
                        or (source != "removal_delta_marginal_aic" and not 0 <= value <= 1)):
                    raise ValueError("Joint WGD parameters disagree")
    if not selected.keys() <= observed:
        raise ValueError("Count table is missing joint WGD clades")
    return selected


def _tails(selection, events):
    if "null_search" not in selection:
        return {}
    diagnostic = selection["null_search"]
    scores = diagnostic["maximum_removal_delta_marginal_aic"]
    if not scores or len(scores) != diagnostic["draws"] or not all(map(math.isfinite, scores)):
        raise ValueError("Invalid joint WGD null draws")
    tails = {}
    for row in diagnostic["branches"]:
        key = row["species_event_id"]
        if key in tails or key not in events or row["branch_id"] != events[key]["branch_id"]:
            raise ValueError("Joint WGD null branch differs from selected clades")
        hits = sum(score >= events[key]["removal_delta_marginal_aic"] for score in scores)
        tails[key] = (hits + 1) / (len(scores) + 1)
        if hits != row["exceedances"] or not math.isclose(row["tail_probability"], tails[key]):
            raise ValueError("Joint WGD null tail differs from simulated maxima")
    if tails.keys() != events.keys():
        raise ValueError("Missing joint WGD null tail")
    return tails


def _assess(row, terminal, strict_cross, fit):
    """These are concordance labels. They must never become per-gene origin calls."""
    if fit["state_converged"] is not True or fit["nuisance_bound_reached"] is not False:
        return "unresolved", "joint_fit_diagnostic"
    if row["removal_delta_marginal_aic"] <= 0 or row["retention"] <= 0:
        return "unresolved", "no_conditional_improvement"
    age, cross, tree = row["self_ks"], row["cross_synteny"], row["tree_vote"]
    if tree == "below_threshold" and (age == "supports" or cross == "supports"):
        return "conflicting", "structural_vs_rooted_tree"
    if tree == "tree_score_supported" and strict_cross and cross == "supports":
        return "supported", "rooted_split_and_unique_cross_paths"
    if strict_cross and cross == "assessed_below_threshold":
        if tree == "tree_score_supported" or age == "supports":
            return "conflicting", "unique_cross_paths_below_threshold"
        return "unresolved", "cross_paths_below_threshold"
    if age == "supports" and (terminal or tree == "tree_score_supported"):
        return "supported", "distributed_self_anchors_within_branch_interval"
    if age == "assessed_below_threshold":
        if row["parent_structural_support"]:
            return "conflicting", "parent_layer_without_separate_age_support"
        return "unresolved", "self_coverage_below_threshold"
    if tree == "below_threshold":
        return "unresolved", "rooted_votes_below_threshold"
    return "candidate", "additional_evidence_needed"


def joint_evidence(tree, model, table, anchors, summaries, positions, opportunity, *,
                   tree_rows=(), cross=None, strict_cross=False, min_coverage=0.2, min_blocks=3):
    """Recompute self/Ks independently even if the primary pipeline used cross blocks."""
    from nwkit.clade_index import CladeIndex
    from nwkit.wgd_count import _count_tree
    from nwkit.wgd_tree import model_mapping

    design, _, _ = _count_tree(tree)
    model_mapping(model, design)
    index = CladeIndex(tree)
    nodes = {index.clade_id_for_node(node): node for node in tree.descendants()}
    daughters = {key: tuple(set(c.leaf_names()) for c in node.children) for key, node in nodes.items()}
    votes = {r["species_event_id"]: r for r in tree_rows}
    events = _events(model, table)
    if not events.keys() <= nodes.keys():
        raise ValueError("Joint selection includes an unknown or root clade")
    selection = model["joint_selection"]
    tails = _tails(selection, events)
    # The duplication-score table omits tips. Make every selected clade, including
    # terminal branches, eligible for the same structural assessment.
    candidates = [dict(species_event_id=k, descendant_taxa=index.csv_for_node(nodes[k]), tree_support="unscored")
                  for k in events]
    self_rows = summarize_events(candidates, anchors, summaries, min_coverage, min_blocks, positions,
                                 synteny_opportunity=opportunity, daughter_taxa=daughters)
    ids = dict(zip(design.clade_ids, design.branch_ids, strict=True))
    rows = {}
    sampled_out = {a["species"] for a in anchors if a["ks_status"] == "not_sampled"}
    for deep in self_rows:
        key = deep["species_event_id"]
        event = events[key]
        parent = index.clade_id_for_node(nodes[key].up)
        c = (cross or {}).get(key, {})
        match = ("supports" if c.get("supported") else "assessed_below_threshold"
                 if c.get("observable") else "unavailable")
        age = deep["synteny_status"]
        observable = next(csv.reader([deep["synteny_observable_species"]]), [])
        if age == "assessed_below_threshold" and sampled_out.intersection(observable):
            age = "sampling_limited"
        vote = votes.get(key, {})
        rows[key] = dict(species_event_id=key, branch_id=ids[key], descendant_taxa=deep["descendant_taxa"],
                         event_fraction=event["event_fraction"], retention=event["retention"],
                         removal_delta_marginal_aic=event["removal_delta_marginal_aic"],
                         null_max_tail=tails.get(key, "NA"), self_ks=age,
                         self_support_species=deep["branch_matched_synteny_species"],
                         self_observable_species=deep["synteny_observable_species"],
                         tree_vote=vote["tree_support"] if int(vote.get("num_eligible_families", 0)) else "unavailable",
                         duplication_score=vote.get("duplication_score", "NA"), cross_synteny=match,
                         parent_branch_id=ids[parent])
    for key, row in rows.items():
        parent = rows.get(index.clade_id_for_node(nodes[key].up), {})
        row["parent_structural_support"] = (parent.get("self_ks") == "supports" or
                                             (strict_cross and parent.get("cross_synteny") == "supports" and
                                              parent.get("tree_vote") == "tree_score_supported"))
        row["assessment"], row["reason"] = _assess(row, nodes[key].is_leaf, strict_cross, selection["fit"])
    return sorted(rows.values(), key=lambda row: row["branch_id"])
