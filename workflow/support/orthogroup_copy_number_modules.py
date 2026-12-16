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

from copy_number_module_sources import audit_sources, refit_subset
from orthogroup_copy_number_trait_selection import load_species_table, read_table
from species_trait_contract import metadata_path, select_analysis_traits
from species_trait_schema import schema_path


def best_overlap(original, refit):
    """Maximum Jaccard per original module, ignoring unassigned families."""
    matches = (original > 0) & (refit > 0)
    width = int(refit.max()) + 1
    pairs, common = np.unique(original[matches] * width + refit[matches], return_counts=True)
    left, right = divmod(pairs, width)
    union = np.bincount(original)[left] + np.bincount(refit)[right] - common
    best = np.zeros(original.max() + 1)
    np.maximum.at(best, left, common / union)
    return best[1:]


def refit_stability(tree, counts, labels, repeats, seed, options):
    """Delete a tenth of the tips and refit the full channel on every draw."""
    rng = np.random.default_rng(seed)
    names = sorted(counts.columns)
    retained = min(len(names) - 1, round(0.9 * len(names)))
    if retained < 2:
        raise ValueError("Stability analysis needs at least three tips.")
    for _ in range(repeats):
        keep = sorted(rng.choice(names, size=retained, replace=False).tolist())
        new = refit_subset(tree, counts, keep, options)
        yield best_overlap(labels, new.labels)
        del new


def discover(tree, counts, minimum, cut, min_support=0.0, repeats=0, seed=0):
    """Keep responses, annotations and quality data out of module discovery."""
    membership, modules, edges = [], [], []
    scores = {}
    support = []
    stability = []
    names = counts.columns.tolist()
    ids = counts.index.tolist()
    values = counts.to_numpy(dtype=float)
    for channel in ("presence", "dosage"):
        options = dict(channel=channel, minimum=minimum, cut=cut, min_support=min_support)
        fit = discover_modules(tree, names, ids, values, **options)
        keys = [""] + [f"{channel}_{i:04d}" for i in range(1, len(fit.scores) + 1)]
        membership.append(
            pd.DataFrame(
                dict(Orthogroup=ids, channel=channel, variable=fit.variable, module=np.asarray(keys)[fit.labels])
            )
        )
        support.append(pd.DataFrame(dict(Orthogroup=ids, channel=channel, support=fit.support)))
        tips = [json.dumps(v, separators=(",", ":")) for v in fit.edges]
        for i, key in enumerate(keys[1:], 1):
            members = fit.labels == i
            scores[key] = fit.scores[i - 1]
            modules.append((key, channel, members.sum(), fit.concentration[i - 1]))
            up = fit.increase[members].mean(axis=0)
            down = fit.decrease[members].mean(axis=0)
            for j, (descendants, inc, dec) in enumerate(zip(tips, up, down, strict=True), 1):
                edges.append((key, j, descendants, inc, dec))
        labels = fit.labels
        del fit
        if repeats and len(keys) > 1:
            for iteration, values_j in enumerate(refit_stability(tree, counts, labels, repeats, seed, options), 1):
                stability.extend((key, iteration, j) for key, j in zip(keys[1:], values_j, strict=True))
    return {
        "membership.tsv": pd.concat(membership, ignore_index=True),
        "stability.tsv": pd.DataFrame(stability, columns=["module", "repeat", "best_jaccard"]),
        "support.tsv": pd.concat(support, ignore_index=True),
        "modules.tsv": pd.DataFrame(modules, columns=["module", "channel", "n_og", "edge_concentration"]),
        "scores.tsv": pd.DataFrame(scores, index=names).rename_axis("species").reset_index(),
        "edges.tsv": pd.DataFrame(
            edges, columns=["module", "edge", "descendant_tips", "mean_increase", "mean_decrease"]
        ),
    }


def load_quality(path, names):
    quality = load_species_table(path)
    if not set(names) <= set(quality.index):
        raise ValueError("Quality table must cover every tree species.")
    if not {"source_type", "busco_complete_pct"} <= set(quality):
        raise ValueError("Quality table requires source_type and busco_complete_pct.")
    quality = quality.loc[names].copy()
    if not quality.source_type.isin(["genome", "transcriptome"]).all():
        raise ValueError("Unknown source_type.")
    quality["busco_complete_pct"] = quality.busco_complete_pct.astype(float)
    if not quality.busco_complete_pct.between(0, 100).all():
        raise ValueError("Expected complete BUSCO percentages in [0, 100].")
    return quality


def load_response(args, names):
    selected, audit = select_analysis_traits(args.traits, args.trait)
    if audit["selected"] != [args.trait]:
        raise ValueError("Specify exactly one binary trait column.")
    traits = load_species_table(args.traits, selected)
    if not set(names) <= set(traits.index):
        raise ValueError("Trait table must cover every tree species.")
    y = traits.loc[names, args.trait].to_numpy(dtype=float)
    if set(y) != {0, 1}:
        raise ValueError("Expected a complete binary trait with both 0 and 1.")
    return y


def associate(tree, scores, args, quality=None, y=None):
    columns = ["trait", "module", "statistic", "p", "bh"]
    if args.trait is None:
        return pd.DataFrame(columns=columns)
    names = scores.species.tolist()
    if y is None:
        y = load_response(args, names)
    if quality is None:
        quality = load_quality(args.quality, names)
    source = quality.loc[names, "source_type"]
    strata = source.eq("transcriptome").to_numpy(int) if source.nunique() > 1 else None
    busco = quality.loc[names, ["busco_complete_pct"]].to_numpy(dtype=float)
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
    if args.quality:
        inputs.append(("quality", args.quality))
    if args.traits:
        inputs.append(("traits", args.traits))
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
    tables = discover(tree, counts, args.minimum, args.cut, args.min_support, args.stability_replicates, args.seed)
    quality = load_quality(args.quality, counts.columns) if args.quality else None
    response = load_response(args, counts.columns) if args.trait else None
    tables["associations.tsv"] = associate(tree, tables["scores.tsv"], args, quality, response)
    if args.audit_sources:
        options = dict(minimum=args.minimum, cut=args.cut, min_support=args.min_support)
        tables.update(audit_sources(tree, counts, tables, quality, options, args.replicates, args.seed, response))
    tables["settings.tsv"] = pd.DataFrame(
        [
            dict(
                minimum=args.minimum,
                cut=args.cut,
                trait=args.trait,
                replicates=args.replicates,
                seed=args.seed,
                min_support=args.min_support,
                stability_replicates=args.stability_replicates,
            )
        ]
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
    parser.add_argument(
        "--audit-sources",
        action="store_true",
        help="Use --quality to compare genome and transcriptome data after discovery, with or without a trait.",
    )
    parser.add_argument("--minimum", type=int, default=5)
    parser.add_argument("--cut", type=float, default=0.35)
    parser.add_argument(
        "--min-support",
        type=float,
        default=0.0,
        help="Minimum agreement after discounting the strongest edge (0 disables pruning).",
    )
    parser.add_argument(
        "--stability-replicates", type=int, default=0, help="Number of 90%% tip subsamples for refitting (default 0)."
    )
    parser.add_argument("--replicates", type=int, default=49999)
    parser.add_argument("--seed", type=int, default=986101)
    args = parser.parse_args()
    if args.audit_sources and not args.quality:
        parser.error("--audit-sources requires --quality.")
    if (args.traits or args.trait or (args.quality and not args.audit_sources)) and not all(
        [args.traits, args.trait, args.quality]
    ):
        parser.error("Supply --traits, --trait and --quality together.")
    if args.stability_replicates < 0:
        parser.error("Expected nonnegative stability replicates.")
    if args.replicates < 2 or args.seed < 0:
        parser.error("Expected at least two replicates and a nonnegative seed.")
    run(args)


if __name__ == "__main__":
    main()
