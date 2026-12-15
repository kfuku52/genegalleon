"""Project MCMCtree age intervals onto retained RADTE species events."""

import argparse
import csv
from pathlib import Path

from nwkit.output_transaction import write_text_output
from nwkit.radte_inputs import species_ages
from nwkit.time_tree import node_age_estimates_and_ranges
from nwkit.tree_formats import validate_age_attributes
from nwkit.util import read_tree, validate_unique_named_leaves


def project_intervals(source, target):
    """Match surviving splits by their two child lineages, independent of order."""
    validate_unique_named_leaves(source, "MCMCtree interval tree")
    table, index, height = species_ages(target)
    target_age = dict(zip(target.traverse(), table.age, strict=True))
    tips = {leaf.name: leaf for leaf in target.leaves()}
    missing = tips.keys() - source.leaf_names()
    if missing:
        raise ValueError(f"MCMCtree interval tree is missing retained species, including {min(missing)}.")
    ages, paths = node_age_estimates_and_ranges(source)
    tolerance = 1e-7 * height
    if paths[source][1] - paths[source][0] > 1e-7 * paths[source][1]:
        raise ValueError("MCMCtree interval tree is not ultrametric.")
    matches = {}
    intervals = {}
    for node in source.traverse(strategy="postorder"):
        if node.is_leaf:
            matches[node] = tips.get(node.name)
            continue
        children = [matches.pop(child) for child in node.children]
        retained = [child for child in children if child is not None]
        if len(retained) < 2:
            # The ancestor of a single retained lineage disappears in pruning.
            matches[node] = retained[0] if retained else None
            continue
        event = retained[0].up
        if len(retained) != 2 or event is None or retained[1].up is not event:
            raise ValueError("MCMCtree splits disagree with the pruned species tree.")
        matches[node] = event
        if abs(ages[node] - target_age[event]) > tolerance:
            raise ValueError("MCMCtree ages disagree with the pruned species tree.")
        props = node.props
        validate_age_attributes(props)
        if "age_ci_low" in props:
            kind = "hpd" if props["age_ci_kind"].lower() == "hpd" else "credible"
            intervals[event] = (props["age_ci_low"], props["age_ci_high"], props["age_ci_level"], kind, "MCMCtree")
    for event in target.traverse():
        if event in intervals:
            yield (index.clade_id_for_node(event), *intervals[event])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True)
    parser.add_argument("--pruned", required=True)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    source = read_tree(args.source, "auto", True)
    target = read_tree(args.pruned, "auto", True)

    def write(handle):
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["species_event_id", "lower", "upper", "level", "kind", "source"])
        writer.writerows(project_intervals(source, target))

    write_text_output(args.output, write)


if __name__ == "__main__":
    main()
