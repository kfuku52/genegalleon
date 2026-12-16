"""Sensitivity of frozen orthogroup modules to genome vs transcriptome sampling."""

import numpy as np
import pandas as pd
from nwkit.conditional_binary import ConditionalBinaryNull, ConditionalTestUnavailable
from nwkit.copy_modules import discover_modules
from scipy.stats import false_discovery_control

SOURCES = ("genome", "transcriptome")
MIN_POSITIVE = 10
MIN_TIPS = 5


def refit_subset(tree, counts, keep, options):
    """Preserve unary paths, including the original stem and branch lengths."""
    sub = tree.copy("deepcopy")
    original = set(sub.leaves())
    retained = set(keep)
    for node in list(sub.traverse("postorder")):
        if node.is_leaf and (node not in original or node.name not in retained):
            node.detach()
    if options.get("false_negative") is not None:
        options = dict(options, false_negative={k: options["false_negative"][k] for k in keep})
    return discover_modules(sub, keep, counts.index.tolist(), counts[keep].to_numpy(dtype=float), **options)


def contrast_pairs(tree, source):
    """Greedy edge-disjoint comparisons, independent of module values and child order."""
    pending = {}
    pairs = []
    for node in tree.traverse("postorder"):
        if node.is_leaf:
            pending[node] = (0.0, node.name)
            continue
        candidates = {}
        for child in node.children:
            if child in pending:
                distance, name = pending.pop(child)
                key = source.at[name]
                choice = (distance + child.dist, name)
                candidates[key] = min(choice, candidates.get(key, choice))
        if len(candidates) == 2:
            pairs.append(tuple(candidates[key][1] for key in SOURCES))
        elif candidates:
            pending[node] = next(iter(candidates.values()))
    return pd.DataFrame(sorted(pairs), columns=SOURCES)


def source_test(tree, scores, quality, replicates, seed, strata=None):
    """Conditional reference distribution for a sampling label, not a causal test."""
    result = pd.DataFrame(index=scores.columns, columns=["source_r", "source_p", "source_bh"], dtype=float)
    source = quality.source_type.eq("transcriptome").to_numpy(int)
    if scores.empty or not np.ptp(source):
        result["test_status"] = "single_source"
        return result
    busco = quality[["busco_complete_pct"]].to_numpy(float)
    try:
        test = ConditionalBinaryNull(tree, scores.index.tolist(), conditioning_strata=strata).test(
            source, scores.to_numpy(), covariates=busco if np.ptp(busco) else None, replicates=replicates, seed=seed
        )
    except ConditionalTestUnavailable as error:
        result["test_status"] = str(error)
        return result
    valid = np.isfinite(test.p_value)
    result["source_r"] = test.statistic
    result["source_p"] = test.p_value
    adjusted = false_discovery_control(np.where(valid, test.p_value, 1.0))
    result["source_bh"] = np.where(valid, adjusted, np.nan)
    result["test_status"] = np.where(valid, "ok", "non_estimable_score")
    return result


def positive_residuals(observed, quality, background):
    """Fit each assigned OG once per stratum on its own positive tips."""
    design = np.column_stack([np.ones(len(quality)), quality.busco_complete_pct, background])
    if quality.source_type.nunique() > 1:
        design = np.column_stack([design, quality.source_type.eq("transcriptome")])
    residuals = np.log1p(observed.where(observed > 0)).to_numpy(copy=True)
    residuals[~np.isfinite(background)] = np.nan
    for col in residuals.T:
        use = np.isfinite(col)
        if use.sum() < MIN_POSITIVE or np.ptp(col[use]) == 0:
            col[:] = np.nan
            continue
        x = design[use]
        col[use] -= x @ np.linalg.lstsq(x, col[use], rcond=None)[0]
        if np.linalg.norm(col[use]) < 1e-9:
            col[:] = np.nan
    return pd.DataFrame(residuals, index=observed.index, columns=observed.columns)


def refit_sources(tree, counts, source, options):
    """Keep all OGs, including invariant and unassigned rows, in both channels."""
    rows = []
    for kind in SOURCES:
        keep = sorted(source.index[source == kind])
        if len(keep) < 3 or len(keep) == len(source):
            continue
        for channel in ("presence", "dosage"):
            fit = refit_subset(tree, counts, keep, dict(options, channel=channel))
            keys = [""] + [f"{kind}_{channel}_{i:04d}" for i in range(1, len(fit.scores) + 1)]
            rows.append(
                pd.DataFrame(
                    dict(
                        source_type=kind,
                        channel=channel,
                        Orthogroup=counts.index,
                        variable=fit.variable,
                        module=np.asarray(keys)[fit.labels],
                    )
                )
            )
            del fit
    if not rows:
        return pd.DataFrame(columns=["source_type", "channel", "Orthogroup", "variable", "module"])
    return pd.concat(rows, ignore_index=True)


def overlap_stats(refit, ids):
    if refit is None:
        return "", np.nan, np.nan, np.nan
    subset, sizes = refit
    rows = subset.loc[ids]
    weights = rows.module.value_counts().drop("", errors="ignore").sort_index()
    if weights.empty:
        return "", 0, 0.0, int(rows.variable.sum())
    j = weights / (len(ids) + sizes.loc[weights.index] - weights)
    key = j.idxmax()
    return key, int(weights[key]), j[key], int(rows.variable.sum())


def median(values):
    return np.median(values) if len(values) else np.nan


def summarize_counts(counts, assigned, quality, refits):
    """Contrast the same sets of families even when source-specific clustering differs."""
    members = assigned.Orthogroup.unique()
    background = counts.drop(index=members)
    bg_mean = np.log1p(background.where(background > 0)).mean(axis=0)
    observed = counts.loc[members].T
    fits = {}
    for key, rows in refits.groupby(["source_type", "channel"]):
        fits[key] = (rows.set_index("Orthogroup"), rows.module.value_counts())
    by_source = {}
    og = pd.DataFrame(index=counts.index)
    for kind in ("all", *SOURCES):
        q = quality if kind == "all" else quality[quality.source_type == kind]
        if kind != "all":
            raw = counts[q.index]
            og[kind + "_detected"] = raw.gt(0).sum(axis=1) if len(q) else np.nan
            og[kind + "_sum"] = raw.sum(axis=1) if len(q) else np.nan
        by_source[kind] = positive_residuals(observed.loc[q.index], q, bg_mean.loc[q.index])
    records = []
    for module, rows in assigned.groupby("module"):
        ids = rows.Orthogroup
        channel = rows.channel.iloc[0]
        pair = np.triu_indices(len(ids), 1)
        corr = {}
        for kind, residual in by_source.items():
            corr[kind] = residual[ids].corr(min_periods=MIN_POSITIVE).to_numpy()[pair]
        common = np.isfinite(corr["genome"]) & np.isfinite(corr["transcriptome"])
        for kind, residual in by_source.items():
            data = observed.loc[residual.index, ids]
            valid = np.isfinite(corr[kind])
            records.append(
                (
                    module,
                    kind,
                    len(data),
                    data.sum(axis=1).median(),
                    data.gt(0).sum(axis=1).median(),
                    int(data.eq(0).all(axis=0).sum()) if len(data) else np.nan,
                    len(pair[0]),
                    valid.sum(),
                    median(corr[kind][valid]),
                    common.sum() if kind != "all" else np.nan,
                    median(corr[kind][common]) if kind != "all" else np.nan,
                    *overlap_stats(fits.get((kind, channel)), ids),
                )
            )
    strata = pd.DataFrame(
        records,
        columns=[
            "module",
            "source_type",
            "n_species",
            "median_sum",
            "median_detected",
            "undetected_ogs",
            "pairs",
            "positive_pairs",
            "positive_r",
            "common_pairs",
            "common_r",
            "best_module",
            "shared_ogs",
            "best_jaccard",
            "variable_ogs",
        ],
    )
    return og, strata


def audit_sources(tree, counts, tables, quality, options, replicates, seed, response=None):
    scores = tables["scores.tsv"].set_index("species")
    source = quality.source_type
    pairs = contrast_pairs(tree, source)
    summary = tables["modules.tsv"][["module", "channel", "n_og"]].set_index("module")
    summary = summary.join(source_test(tree, scores, quality, replicates, seed))
    if response is not None:
        conditioned = source_test(tree, scores, quality, replicates, seed, strata=response)
        conditioned.columns = ["conditioned_r", "conditioned_p", "conditioned_bh", "conditioned_status"]
        summary = summary.join(conditioned)
    summary["contrasts"] = len(pairs)
    delta = scores.loc[pairs.transcriptome].to_numpy() - scores.loc[pairs.genome].to_numpy()
    summary["median_score_delta"] = pd.Series(np.median(delta, axis=0), index=scores.columns) if len(pairs) else np.nan
    membership = tables["membership.tsv"]
    assigned = membership[membership.module != ""]
    refits = refit_sources(tree, counts, source, options)
    og, strata = summarize_counts(counts.astype(float), assigned, quality, refits)
    both = all((source == key).sum() >= MIN_TIPS for key in SOURCES)
    for kind, other in (SOURCES, SOURCES[::-1]):
        exclusive = og[kind + "_detected"].ge(MIN_TIPS) & og[other + "_detected"].eq(0)
        hits = assigned.join(exclusive.rename("hit"), on="Orthogroup").groupby("module").hit.sum()
        summary[kind + "_only"] = hits if both else np.nan
        summary[kind + "_jaccard"] = strata[strata.source_type == kind].set_index("module").best_jaccard
    gap = summary[["genome_only", "transcriptome_only"]].max(axis=1) >= 0.2 * summary.n_og
    signal = summary.source_bh <= 0.05
    limited = (len(pairs) < MIN_TIPS) | summary.source_bh.isna()
    summary["limited_comparison"] = limited
    summary["screen"] = np.select(
        [gap & signal, gap, signal, limited],
        ["coverage_and_score", "coverage", "score", "insufficient"],
        default="no_flag",
    )
    return {
        "source_modules.tsv": summary.reset_index(),
        "source_strata.tsv": strata,
        "source_pairs.tsv": pairs,
        "source_ogs.tsv": og.reset_index(),
        "source_refits.tsv": refits,
    }
