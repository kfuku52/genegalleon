#!/usr/bin/env python3
"""Discover co-changing orthogroups, optionally testing one complete binary trait."""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from nwkit.conditional_binary import ConditionalBinaryNull
from nwkit.copy_modules import discover_modules
from nwkit.file_paths import validate_outputs_do_not_replace_inputs
from nwkit.output_transaction import output_transaction
from nwkit.rooting_state import require_rooted
from nwkit.util import read_tree
from scipy.stats import false_discovery_control

SUPPORT = Path(__file__).resolve().parent
if str(SUPPORT) not in sys.path:
    sys.path.insert(0, str(SUPPORT))

from orthogroup_copy_number_trait_selection import load_species_table, read_table
from species_trait_contract import metadata_path, select_analysis_traits
from species_trait_schema import schema_path


def discover(tree, counts, minimum, cut):
    """Keep responses, annotations and quality data out of module discovery."""
    membership, modules, edges = [], [], []
    scores = {}
    names = counts.columns.tolist()
    ids = counts.index.tolist()
    values = counts.to_numpy(dtype=float)
    for channel in ("presence", "dosage"):
        fit = discover_modules(tree, names, ids, values, channel=channel, minimum=minimum, cut=cut)
        keys = [""] + [f"{channel}_{i:04d}" for i in range(1, len(fit.scores) + 1)]
        membership.append(
            pd.DataFrame(
                dict(Orthogroup=ids, channel=channel, variable=fit.variable, module=np.asarray(keys)[fit.labels])
            )
        )
        tips = [json.dumps(v, separators=(",", ":")) for v in fit.edges]
        for i, key in enumerate(keys[1:], 1):
            members = fit.labels == i
            scores[key] = fit.scores[i - 1]
            modules.append((key, channel, members.sum(), fit.concentration[i - 1]))
            up = fit.increase[members].mean(axis=0)
            down = fit.decrease[members].mean(axis=0)
            for j, (descendants, inc, dec) in enumerate(zip(tips, up, down, strict=True), 1):
                edges.append((key, j, descendants, inc, dec))
        del fit
    return {
        "membership.tsv": pd.concat(membership, ignore_index=True),
        "modules.tsv": pd.DataFrame(modules, columns=["module", "channel", "n_og", "edge_concentration"]),
        "scores.tsv": pd.DataFrame(scores, index=names).rename_axis("species").reset_index(),
        "edges.tsv": pd.DataFrame(
            edges, columns=["module", "edge", "descendant_tips", "mean_increase", "mean_decrease"]
        ),
    }


def associate(tree, scores, args):
    columns = ["trait", "module", "statistic", "p", "bh"]
    if args.trait is None:
        return pd.DataFrame(columns=columns)
    selected, audit = select_analysis_traits(args.traits, args.trait)
    if audit["selected"] != [args.trait]:
        raise ValueError("Specify exactly one binary trait column.")
    traits = load_species_table(args.traits, selected)
    quality = load_species_table(args.quality)
    names = scores.species.tolist()
    if not set(names) <= set(traits.index) or not set(names) <= set(quality.index):
        raise ValueError("Trait and quality tables must cover every tree species.")
    y = traits.loc[names, args.trait].to_numpy(dtype=float)
    if set(y) != {0, 1}:
        raise ValueError("Expected a complete binary trait with both 0 and 1.")
    if not {"source_type", "busco_complete_pct"} <= set(quality):
        raise ValueError("Quality table requires source_type and busco_complete_pct.")
    source = quality.loc[names, "source_type"]
    if not source.isin(["genome", "transcriptome"]).all():
        raise ValueError("Unknown source_type.")
    strata = source.eq("transcriptome").to_numpy(int) if source.nunique() > 1 else None
    busco = quality.loc[names, ["busco_complete_pct"]].to_numpy(dtype=float)
    if not ((busco >= 0) & (busco <= 100)).all():
        raise ValueError("Expected complete BUSCO percentages in [0, 100].")
    predictors = scores.set_index("species")
    if predictors.empty:
        return pd.DataFrame(columns=columns)
    model = ConditionalBinaryNull(tree, names, conditioning_strata=strata)
    test = model.test(y, predictors.to_numpy(), covariates=busco, replicates=args.replicates, seed=args.seed)
    # Count non-estimable modules in the planned family and keep their results missing.
    valid = np.isfinite(test.p_value)
    adjusted = false_discovery_control(np.where(valid, test.p_value, 1.0))
    return pd.DataFrame(
        dict(
            trait=args.trait,
            module=predictors.columns,
            statistic=test.statistic,
            p=test.p_value,
            bh=np.where(valid, adjusted, np.nan),
        )
    )


def run(args):
    inputs = [("copy_number", args.copy_number), ("tree", args.tree)]
    if args.traits:
        inputs.extend([("traits", args.traits), ("quality", args.quality)])
        for path in (schema_path(args.traits), metadata_path(Path(args.traits))):
            if path.exists():
                inputs.append((path.name, str(path)))
    tree = read_tree(args.tree, "auto", True)
    require_rooted(tree, "Copy-number modules require a rooted species tree.")
    for leaf in tree.leaves():
        leaf.name = leaf.name.replace(" ", "_")
    frame = read_table(args.copy_number)
    if "Orthogroup" not in frame:
        raise ValueError("Missing Orthogroup column.")
    counts = frame.set_index("Orthogroup").drop(columns=["besthit_0.95"], errors="ignore")
    counts.columns = counts.columns.str.replace(" ", "_", regex=False)
    tables = discover(tree, counts, args.minimum, args.cut)
    tables["associations.tsv"] = associate(tree, tables["scores.tsv"], args)
    tables["settings.tsv"] = pd.DataFrame(
        [dict(minimum=args.minimum, cut=args.cut, trait=args.trait, replicates=args.replicates, seed=args.seed)]
    )
    targets = [Path(args.outdir) / name for name in tables]
    validate_outputs_do_not_replace_inputs(inputs, [(target.name, str(target)) for target in targets])
    with output_transaction(targets, create_parents=True) as staged:
        for target in targets:
            tables[target.name].to_csv(staged[target], sep="\t", index=False, na_rep="NA")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("copy-number", "tree", "outdir"):
        parser.add_argument("--" + name, required=True)
    for name in ("traits", "trait", "quality"):
        parser.add_argument("--" + name)
    parser.add_argument("--minimum", type=int, default=5)
    parser.add_argument("--cut", type=float, default=0.35)
    parser.add_argument("--replicates", type=int, default=49999)
    parser.add_argument("--seed", type=int, default=986101)
    args = parser.parse_args()
    options = [args.traits, args.trait, args.quality]
    if any(v is not None for v in options) and not all(options):
        parser.error("Supply --traits, --trait and --quality together.")
    if args.replicates < 2 or args.seed < 0:
        parser.error("Expected at least two replicates and a nonnegative seed.")
    run(args)


if __name__ == "__main__":
    main()
