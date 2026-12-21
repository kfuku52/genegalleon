"""Bridge a complete, tree-ordered GeneGalleon cohort to NWKIT's binary scan."""

import argparse
import csv
import os

import numpy as np
from nwkit.binary_scan import BinaryScan
from nwkit.util import read_tree

MULTIPLE = "conditional-ctmc-multiple"
COMPARISONS = (
    "planned",
    "alpha",
    "raw_bh",
    "raw_by",
    "calibrated_p",
    "calibrated_bh",
    "discrete_by",
    "minimum_p",
    "tarone_k",
    "tarone_testable",
    "tarone_reject",
    "discrete_bonferroni",
    "minp",
)


def conditional_rows(
    tree,
    names,
    response,
    predictors,
    replicates,
    seed,
    adjustments,
    method="conditional-ctmc",
    planned=None,
    alpha=0.05,
):
    from nwkit.conditional_binary import ConditionalBinaryNull, ConditionalTestUnavailable

    source = adjustments.get("source_indicator")
    columns = [values for key, values in adjustments.items() if key != "source_indicator"]
    covariates = np.column_stack(columns) if columns else None
    family = None
    try:
        if method == MULTIPLE:
            from nwkit.conditional_multiple import test_family

            null = ConditionalBinaryNull(tree, names, conditioning_strata=source)
            family = test_family(
                null,
                response,
                predictors,
                replicates=replicates,
                seed=seed,
                covariates=covariates,
                planned=planned,
                alpha=alpha,
                workers=max(1, min(4, int(os.environ.get("GG_TASK_CPUS", "1")))),
            )
            test = family.raw
        else:
            null = ConditionalBinaryNull(tree, names)
            test = null.test(
                response, predictors, replicates=replicates, seed=seed, strata=source, covariates=covariates
            )
    except ConditionalTestUnavailable as exc:
        for i in range(predictors.shape[1]):
            yield {"index": i + 1, "inference_status": "adjustment-unavailable", "error_message": str(exc)}
        return
    detail = f"adjustment={','.join(adjustments) or 'none'} effective_replicates={test.effective_replicates}"
    if source is not None:
        detail += f" stratum1_positive={int(source @ response)} stratum1_size={int(source.sum())}"
    for i, p in enumerate(test.p_value):
        row = {
            "index": i + 1,
            "statistic": test.statistic[i],
            "pval": p,
            "inference_status": method if np.isfinite(p) else "rank-deficient",
            "optimizer_message": (
                f"positive_tips={test.positive_tips} positive_clades={test.positive_clades} "
                f"replicates={replicates} seed={seed} {detail} "
                f"r_strong={test.correlations[0, i]} p_strong={test.component_p_values[0, i]} "
                f"r_moderate={test.correlations[1, i]} p_moderate={test.component_p_values[1, i]}"
            ),
        }

        if family is not None and np.isfinite(p):
            for field in COMPARISONS:
                value = getattr(family, field)
                if isinstance(value, np.ndarray):
                    value = value[i]
                row["ctmc_" + field] = int(value) if field == "tarone_reject" else value
        yield row


def fit_rows(scan, x, method, replicates, seed):
    if method == "score-bootstrap":
        scores, pvalues = scan.bootstrap_scores(x, replicates=replicates, seed=seed)
    for index, predictor in enumerate(x.T):
        row = {"index": index + 1}
        try:
            if method == "score-bootstrap":
                fit = scan.null
                row.update(
                    statistic=scores[index],
                    pval=pvalues[index],
                    inference_status="score-bootstrap" if np.isfinite(pvalues[index]) else "rank-deficient",
                )
            else:
                test = scan.test(predictor, method=method, replicates=replicates, seed=seed)
                fit = test.fit
                row.update(
                    statistic=test.statistic,
                    pval=test.p_value,
                    inference_status=test.status,
                    standard_error=test.standard_error,
                    confidence_interval_lower=test.lower,
                    confidence_interval_upper=test.upper,
                )
                if method != "score":
                    row["coefficient"] = fit.coefficients[1, 0]
            row.update(
                logLik=fit.log_likelihood,
                evolutionary_rate=fit.component_variances["phylogenetic"],
                optimizer_converged="yes" if fit.optimizer_converged else "no",
                boundary_warning="yes" if fit.boundary_warning else "no",
                separation_warning="yes" if fit.separation_warning else "no",
                optimizer_message=fit.optimizer_message,
            )
        except (ValueError, RuntimeError, FloatingPointError, np.linalg.LinAlgError) as exc:
            row.update(inference_status="fit-failed", error_message=" ".join(str(exc).split()))
        yield row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tree")
    parser.add_argument("cohort")
    parser.add_argument("output")
    parser.add_argument(
        "method",
        choices=(
            "wald",
            "likelihood-ratio",
            "score",
            "null-bootstrap",
            "score-bootstrap",
            "conditional-ctmc",
            MULTIPLE,
        ),
    )
    parser.add_argument("replicates", type=int)
    parser.add_argument("seed", type=int)
    parser.add_argument("--planned", type=int)
    parser.add_argument("--alpha", type=float, default=0.05)
    args = parser.parse_args()
    tree = read_tree(args.tree, "auto", True, quiet=True)
    with open(args.cohort, encoding="utf-8", newline="") as handle:
        header, *rows = csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
    first = header.index("x1")
    if header[:2] != ["species", "response"] or header[first:] != [f"x{i + 1}" for i in range(len(header) - first)]:
        raise ValueError("Unexpected cohort column order.")
    values = np.asarray([r[1:] for r in rows], dtype=float)
    if values.shape != (len(rows), len(header) - 1) or not np.isfinite(values).all():
        raise ValueError("Invalid or incomplete cohort.")
    names = [r[0] for r in rows]
    predictors = values[:, first - 1 :]
    if args.method in ("conditional-ctmc", MULTIPLE):
        if len(set(header)) != len(header):
            raise ValueError("Duplicate conditional cohort columns.")
        adjustments = {header[i]: values[:, i - 1] for i in range(2, first)}
        results = conditional_rows(
            tree,
            names,
            values[:, 0],
            predictors,
            args.replicates,
            args.seed,
            adjustments,
            args.method,
            args.planned,
            args.alpha,
        )
    else:
        scan = BinaryScan(tree, names, values[:, 0], values[:, 1 : first - 1])
        results = fit_rows(scan, predictors, args.method, args.replicates, args.seed)
    fields = (
        "index",
        "coefficient",
        "standard_error",
        "statistic",
        "pval",
        "confidence_interval_lower",
        "confidence_interval_upper",
        "logLik",
        "evolutionary_rate",
        "optimizer_converged",
        "boundary_warning",
        "separation_warning",
        "optimizer_message",
        "inference_status",
        "error_message",
    )
    if args.method == MULTIPLE:
        fields += tuple("ctmc_" + name for name in COMPARISONS)
    with open(args.output, "x", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)


if __name__ == "__main__":
    main()
