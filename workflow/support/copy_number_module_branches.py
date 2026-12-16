#!/usr/bin/env python3
"""Test fixed copy-number module runs jointly on a single binary trait."""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from nwkit.copy_branch import module_branch_tests
from nwkit.copy_modules import _topology
from nwkit.file_paths import validate_outputs_do_not_replace_inputs
from nwkit.output_transaction import output_transaction
from nwkit.rooting_state import require_rooted
from nwkit.util import read_tree
from scipy.stats import false_discovery_control

SUPPORT = Path(__file__).resolve().parent
if str(SUPPORT) not in sys.path:
    sys.path.insert(0, str(SUPPORT))

from orthogroup_copy_number_modules import load_quality, load_response, metadata_path, schema_path


def load_run(folder, names, edges, inputs, use_common):
    def table(filename):
        path = Path(folder) / filename
        inputs.append((filename, str(path)))
        return pd.read_table(path, keep_default_na=False)

    scores = table("scores.tsv").set_index("species")
    if set(scores.index) != set(names) or not scores.index.is_unique or not len(scores.columns):
        raise ValueError("Expected one score per tree species for each module.")
    scores = scores.loc[names]
    changes = table("edges.tsv")
    if set(changes.module) != set(scores):
        raise ValueError("Module identifiers differ between edges and scores.")
    expected = np.arange(1, len(edges) + 1)
    tips = [json.dumps(e, separators=(",", ":")) for e in edges]
    profiles = []
    for module, group in changes.groupby("module", sort=False):
        if not np.array_equal(group.edge, expected) or group.descendant_tips.tolist() != tips:
            raise ValueError(f"Tree edge mismatch for {module}.")
        prob = group[["mean_increase", "mean_decrease"]].to_numpy(float)
        if not np.isfinite(prob).all() or (prob < 0).any() or (prob.sum(axis=1) > 1 + 1e-10).any():
            raise ValueError("Invalid edge probabilities.")
        profiles.append(prob[:, 0] - prob[:, 1])
    scores = scores[changes.module.unique()]
    common = []
    if use_common:
        background = table("common.tsv")
        if set(background.channel) != {"presence", "dosage"}:
            raise ValueError("Expected both common channels.")
        for _, group in background.groupby("channel"):
            if not np.array_equal(group.edge, expected):
                raise ValueError("Missing common edges.")
            common.append(group.change.to_numpy(float))
    return scores, np.asarray(profiles), common


def run(args):
    tree = read_tree(args.tree, "auto", True)
    require_rooted(tree, "Module associations require a rooted tree.")
    for leaf in tree.leaves():
        leaf.name = leaf.name.replace(" ", "_")
    names = [v.name for v in tree.leaves()]
    edges = _topology(tree, names)[2]
    quality = load_quality(args.quality, names)
    y = load_response(args, names)
    strata = quality.source_type.eq("transcriptome").to_numpy(int) if quality.source_type.nunique() > 1 else None
    inputs = [("tree", args.tree), ("quality", args.quality), ("traits", args.traits)]
    for path in (schema_path(args.traits), metadata_path(Path(args.traits))):
        if path.exists():
            inputs.append((path.name, str(path)))
    keys, profiles, scores, common = [], [], [], []
    labels = set()
    for item in args.run:
        label, _, folder = item.partition("=")
        if not folder or not label or label in labels:
            raise ValueError("Supply a unique LABEL=DIR for each --run.")
        labels.add(label)
        frame, changes, background = load_run(folder, names, edges, inputs, args.common)
        keys.extend((label, key) for key in frame)
        profiles.extend(changes)
        scores.append(frame.to_numpy(float))
        common.extend(background)
    tests, parts, diagnostics = module_branch_tests(
        tree, names, y, profiles, np.column_stack(scores), strata=strata,
        covariates=quality[["busco_complete_pct"]].to_numpy(float), common=common or None,
        replicates=args.replicates, seed=args.seed, match_sizes=args.match_sizes,
    )
    index = pd.MultiIndex.from_tuples(keys, names=["run", "module"])
    results = pd.concat([pd.DataFrame(dict(test=k, **v), index=index) for k, v in tests.items()]).reset_index()
    results["bh"] = false_discovery_control(results.p)
    contributions = pd.DataFrame(parts, index=index).reset_index()
    contributions["strongest_descendants"] = [json.dumps(edges[i - 1]) for i in contributions.strongest_edge]
    settings = dict(
        trait=args.trait, seed=args.seed, replicates=args.replicates, match_sizes=args.match_sizes,
        common=args.common, tests=len(results), **diagnostics,
    )
    tables = {"tests.tsv": results, "contributions.tsv": contributions, "randomization.tsv": pd.DataFrame([settings])}
    targets = [Path(args.outdir) / name for name in tables]
    validate_outputs_do_not_replace_inputs(inputs, [(target.name, str(target)) for target in targets])
    with output_transaction(targets, create_parents=True) as staged:
        for target in targets:
            tables[target.name].to_csv(staged[target], sep="\t", index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", action="append", required=True, metavar="LABEL=DIR", help="Frozen module output.")
    for key in ("tree", "quality", "traits", "trait", "outdir"):
        parser.add_argument("--" + key, required=True)
    parser.add_argument("--common", action="store_true", help="Project out catalog directions from common.tsv.")
    parser.add_argument("--match-sizes", action="store_true", help="Also condition on positive clade size bins.")
    parser.add_argument("--replicates", type=int, default=49999)
    parser.add_argument("--seed", type=int, default=986101)
    run(parser.parse_args())


if __name__ == "__main__":
    main()
