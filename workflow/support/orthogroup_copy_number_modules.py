#!/usr/bin/env python3
"""Discover co-changing orthogroups, optionally testing one complete binary trait."""

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from nwkit.conditional_binary import ConditionalBinaryNull
from nwkit.copy_calibration import calibrate_detection
from nwkit.copy_evidence import module_evidence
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


def select_catalog(args, names):
    """Apply the original catalog-wide filters before restricting counts to the tree."""
    rows, seen = [], set()
    with open(args.annotated_counts, encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t", strict=True)
        header = next(reader, [])
        if header[:1] != ["Orthogroup"] or "Total" not in header or len(set(header)) != len(header):
            raise ValueError("Expected unique catalog headers starting with Orthogroup and including Total.")
        end = header.index("Total")
        species = [key.replace(" ", "_") for key in header[1:end]]
        if len(set(species)) != len(species) or not all(key.strip() for key in header[1:end]):
            raise ValueError("Expected unique non-empty catalog species.")
        if len(set(names)) != len(names) or not set(names) <= set(species):
            raise ValueError("Catalog must cover every tree species exactly once.")
        columns = [species.index(key) for key in names]
        hits = [i for i in range(end + 1, len(header)) if header[i].startswith("besthit_")]
        if not hits or any(not key.startswith(("geneid_", "besthit_")) for key in header[end + 1 :]):
            raise ValueError("Expected representative annotations including besthit_ columns after Total.")
        for line, row in enumerate(reader, 2):
            if len(row) != len(header):
                raise ValueError(f"Wrong number of catalog fields at row {line}.")
            if not row[0].strip() or row[0] in seen:
                raise ValueError(f"Expected unique non-empty Orthogroup at row {line}.")
            seen.add(row[0])
            if not all(map(str.isdecimal, row[1 : end + 1])):
                raise ValueError(f"Expected nonnegative integer counts at row {line}.")
            values = list(map(int, row[1:end]))
            total = int(row[end])
            if sum(values) != total:
                raise ValueError(f"Total does not match species counts at row {line}.")
            if total < args.min_genes or (args.max_genes is not None and total > args.max_genes):
                continue
            present = len(species) - values.count(0)
            if present < args.min_species or 100 * present < args.min_percent_species_coverage * len(species):
                continue
            if not any(row[i].strip() not in ("", "-", "NA") for i in hits):
                continue
            rows.append([row[0], *(values[i] for i in columns), *(row[i] for i in hits)])
    if not rows:
        raise ValueError("No orthogroups passed catalog selection.")
    catalog = pd.DataFrame(rows, columns=["Orthogroup", *names, *(header[i] for i in hits)])
    summary = dict(
        catalog_species=len(species),
        tree_species=len(names),
        catalog_ogs=len(seen),
        selected_ogs=len(rows),
        min_genes=args.min_genes,
        max_genes=args.max_genes,
        min_species=args.min_species,
        min_percent_species_coverage=args.min_percent_species_coverage,
    )
    return catalog.set_index("Orthogroup")[names], {
        "module_catalog.tsv": catalog,
        "selection.tsv": pd.DataFrame([summary]),
    }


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


def discover(
    tree, counts, minimum, cut, min_support=0.0, repeats=0, seed=0, dosage_top=None,
    dosage_model="ctmc", false_negative=None, evidence_replicates=0, strata=None,
):
    """Keep responses, annotations and quality data out of module discovery."""
    membership, modules, edges = [], [], []
    evidence = {}
    scores = {}
    support = []
    stability = []
    names = counts.columns.tolist()
    ids = counts.index.tolist()
    values = counts.to_numpy(dtype=float)
    for channel in ("presence", "dosage"):
        options = dict(
            channel=channel,
            minimum=minimum,
            cut=cut,
            min_support=min_support,
            dosage_top=dosage_top,
            dosage_model=dosage_model,
            false_negative=false_negative,
        )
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
        if evidence_replicates:
            result = module_evidence(
                tree, names, ids, values, fit, strata=strata, minimum=minimum, cut=cut, min_support=min_support,
                seed=seed, recluster=evidence_replicates,
            )
            evidence[channel] = evidence_tables(result, keys, fit.labels, ids)
            for frame in evidence[channel].values():
                frame.insert(0, "channel", channel)
        labels = fit.labels
        del fit
        if repeats and len(keys) > 1:
            for iteration, values_j in enumerate(refit_stability(tree, counts, labels, repeats, seed, options), 1):
                stability.extend((key, iteration, j) for key, j in zip(keys[1:], values_j, strict=True))
    tables = {}
    if evidence:
        for name in evidence["presence"]:
            tables[name] = pd.concat([v[name] for v in evidence.values()], ignore_index=True)
    return {
        **tables,
        "membership.tsv": pd.concat(membership, ignore_index=True),
        "stability.tsv": pd.DataFrame(stability, columns=["module", "repeat", "best_jaccard"]),
        "support.tsv": pd.concat(support, ignore_index=True),
        "modules.tsv": pd.DataFrame(modules, columns=["module", "channel", "n_og", "edge_concentration"]),
        "scores.tsv": pd.DataFrame(scores, index=names).rename_axis("species").reset_index(),
        "edges.tsv": pd.DataFrame(
            edges, columns=["module", "edge", "descendant_tips", "mean_increase", "mean_decrease"]
        ),
    }


def evidence_tables(result, keys, labels, ids):
    maxima = result.null_max
    return {
        "evidence.tsv": pd.DataFrame(dict(
            module=keys[1:], strength=result.strength, matched_tail=result.matched_tail,
            shuffle_max_tail=(1 + (maxima[:, None] >= result.strength - 1e-12).sum(axis=0)) / (1 + len(maxima)),
            cutoff=result.cutoff,
        )),
        "expansion.tsv": pd.DataFrame(dict(
            Orthogroup=ids, member=labels > 0, target=np.asarray(keys)[result.target],
            score=result.score, support=result.support, proposed=result.proposed,
        )),
        "shuffle.tsv": pd.DataFrame(dict(
            repeat=np.arange(1, len(maxima) + 1), n_modules=result.null_count, max_strength=maxima,
        )),
        "common.tsv": pd.DataFrame(dict(edge=np.arange(1, len(result.common) + 1), change=result.common)),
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


def fit_observation(tree, counts, path, folds, seed):
    frame = load_species_table(path)
    names = counts.columns.tolist()
    if "busco_missing_pct" not in frame or set(frame.index) != set(names):
        raise ValueError("Expected busco_missing_pct for each tree species exactly once.")
    pct = frame.loc[names, "busco_missing_pct"].astype(float)
    fit = calibrate_detection(
        tree, names, counts.index.tolist(), counts.to_numpy(dtype=float), (pct / 100).to_dict(),
        folds=folds, seed=seed,
    )
    sizes = fit.fold_sizes
    profile = pd.DataFrame({
        "alpha": fit.candidates,
        "log_loss": fit.mean_loss(),
        "brier": np.average(fit.brier.mean(axis=2), axis=1, weights=sizes),
        "predicted_zero": np.average(fit.predicted_zero.mean(axis=2), axis=1, weights=sizes),
        "selected": fit.candidates == fit.alpha,
    })
    by_fold = pd.DataFrame({
        "fold": np.arange(1, folds + 1), "test_ogs": sizes, "train_alpha": fit.fold_alpha,
        "log_loss": fit.cross_fitted(fit.log_loss).mean(axis=1),
        "brier": fit.cross_fitted(fit.brier).mean(axis=1),
    })
    species = pd.DataFrame({
        "species": names, "busco_missing_pct": pct.to_numpy(), "alpha": fit.alpha,
        "observed_zero": (counts.to_numpy(dtype=float) == 0).mean(axis=0),
        "predicted_zero": np.average(fit.cross_fitted(fit.predicted_zero), axis=0, weights=sizes),
        "log_loss": np.average(fit.cross_fitted(fit.log_loss), axis=0, weights=sizes),
        "brier": np.average(fit.cross_fitted(fit.brier), axis=0, weights=sizes),
    })
    return fit.false_negative, {
        "alpha_profile.tsv": profile,
        "alpha_folds.tsv": by_fold,
        "alpha_species.tsv": species,
        "alpha_families.tsv": pd.DataFrame({"Orthogroup": counts.index, "fold": fit.fold}),
    }


def run(args):
    inputs = [("counts", args.copy_number or args.annotated_counts), ("tree", args.tree)]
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
    selection = {}
    if args.annotated_counts:
        names = [leaf.name for leaf in tree.leaves()]
        counts, selection = select_catalog(args, names)
    else:
        frame = read_table(args.copy_number)
        if "Orthogroup" not in frame:
            raise ValueError("Missing Orthogroup column.")
        counts = frame.set_index("Orthogroup").drop(columns=["besthit_0.95"], errors="ignore")
        counts.columns = counts.columns.str.replace(" ", "_", regex=False)
    if sorted(counts.columns) != sorted(leaf.name for leaf in tree.leaves()):
        raise ValueError("Names must match all tree tips exactly once.")
    missing = None
    calibration = {}
    if args.fit_busco_alpha:
        inputs.append(("busco_missing", args.fit_busco_alpha))
        missing, calibration = fit_observation(
            tree, counts, args.fit_busco_alpha, args.calibration_folds, args.seed
        )
        print(f"Estimated BUSCO alpha = {calibration['alpha_species.tsv'].alpha.iloc[0]:.8g}", flush=True)
    elif args.false_negative:
        inputs.append(("false_negative", args.false_negative))
        frame = load_species_table(args.false_negative)
        if "false_negative" not in frame or set(frame.index) != set(counts.columns):
            raise ValueError("Expected false_negative for each tree species exactly once.")
        missing = frame.false_negative.astype(float).to_dict()
    options = dict(
        false_negative=missing,
        minimum=args.minimum,
        cut=args.cut,
        min_support=args.min_support,
        dosage_top=args.dosage_top,
        dosage_model=args.dosage_model,
    )
    quality = load_quality(args.quality, counts.columns) if args.quality else None
    strata = quality.source_type.eq("transcriptome").to_numpy(int) if quality is not None else None
    tables = discover(
        tree, counts, repeats=args.stability_replicates, seed=args.seed, **options,
        evidence_replicates=args.evidence_replicates, strata=strata,
    )
    if args.dosage_model == "hurdle":
        tables["observation.tsv"] = pd.DataFrame(
            {"species": counts.columns, "false_negative": [(missing or {}).get(k, 0.0) for k in counts.columns]}
        )
    tables.update(calibration)
    tables.update(selection)
    response = load_response(args, counts.columns) if args.trait else None
    tables["associations.tsv"] = associate(tree, tables["scores.tsv"], args, quality, response)
    if args.audit_sources:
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
                dosage_top=args.dosage_top,
                input_mode="annotated" if args.annotated_counts else "matrix",
                dosage_model=args.dosage_model,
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
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--copy-number", help="Prepared matrix with one column per tree species.")
    source.add_argument("--annotated-counts", help="Full Orthogroups.GeneCount.annotated.tsv before selection.")
    selection = parser.add_argument_group("Annotated catalog selection (requires at least one representative hit)")
    selection.add_argument("--min-genes", type=int, help="Minimum total genes (default 4).")
    selection.add_argument("--max-genes", type=int, help="Inclusive maximum total genes (default unlimited).")
    selection.add_argument("--min-species", type=int, help="Minimum occupied species (default 2).")
    selection.add_argument("--min-percent-species-coverage", type=float, help="Minimum catalog coverage (default 50).")
    parser.add_argument(
        "--dosage-model",
        choices=("ctmc", "brownian", "hurdle"),
        default="ctmc",
        help="Use binned states (ctmc, default) continuous log1p (brownian), or joint occupancy and log dosage (hurdle).",
    )
    error = parser.add_mutually_exclusive_group()
    error.add_argument(
        "--fit-busco-alpha", metavar="TSV", help="Fit hurdle detection errors from species and busco_missing_pct."
    )
    parser.add_argument("--calibration-folds", type=int, help="Outer OG folds for --fit-busco-alpha (default 5).")
    error.add_argument("--false-negative", help="Species and false_negative TSV for hurdle (default zero).")
    parser.add_argument("--dosage-top", type=int, help="Start of last CTMC dosage bin (default 2048, legacy 16).")
    for name in ("tree", "outdir"):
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
    parser.add_argument("--evidence-replicates", type=int, default=0, help="Recluster stratified edge shuffles.")
    parser.add_argument("--replicates", type=int, default=49999)
    parser.add_argument("--seed", type=int, default=986101)
    args = parser.parse_args()
    if args.fit_busco_alpha:
        if args.dosage_model != "hurdle":
            parser.error("--fit-busco-alpha requires --dosage-model hurdle.")
        if args.calibration_folds is None:
            args.calibration_folds = 5
        if args.calibration_folds < 2:
            parser.error("Expected at least two calibration folds.")
    elif args.calibration_folds is not None:
        parser.error("--calibration-folds requires --fit-busco-alpha.")
    if args.false_negative and args.dosage_model != "hurdle":
        parser.error("--false-negative requires --dosage-model hurdle.")
    if args.dosage_model != "ctmc" and args.dosage_top is not None:
        parser.error("--dosage-top applies only to --dosage-model ctmc.")
    if args.dosage_model == "ctmc" and args.dosage_top is None:
        args.dosage_top = 2048
    if args.annotated_counts:
        if args.min_genes is None:
            args.min_genes = 4
        if args.min_species is None:
            args.min_species = 2
        if args.min_percent_species_coverage is None:
            args.min_percent_species_coverage = 50
        if args.min_genes < 1 or (args.max_genes is not None and args.max_genes < args.min_genes):
            parser.error("Expected positive ordered gene limits.")
        if args.min_species < 1 or not 0 <= args.min_percent_species_coverage <= 100:
            parser.error("Expected positive minimum species and coverage in [0, 100].")
    elif any(
        x is not None for x in (args.min_genes, args.max_genes, args.min_species, args.min_percent_species_coverage)
    ):
        parser.error("Catalog selection options require --annotated-counts.")
    if args.audit_sources and not args.quality:
        parser.error("--audit-sources requires --quality.")
    if args.evidence_replicates < 0:
        parser.error("Expected nonnegative evidence replicates.")
    if (args.traits or args.trait or (args.quality and not (args.audit_sources or args.evidence_replicates))) and not all(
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
