"""Bridge a complete, tree-ordered GeneGalleon cohort to NWKIT's binary scan."""

import argparse
import csv

import numpy as np
from nwkit.binary_scan import BinaryScan
from nwkit.util import read_tree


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
    parser.add_argument("method", choices=("wald", "likelihood-ratio", "score", "null-bootstrap", "score-bootstrap"))
    parser.add_argument("replicates", type=int)
    parser.add_argument("seed", type=int)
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
    scan = BinaryScan(tree, [r[0] for r in rows], values[:, 0], values[:, 1 : first - 1])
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
    with open(args.output, "x", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(fit_rows(scan, values[:, first - 1 :], args.method, args.replicates, args.seed))


if __name__ == "__main__":
    main()
