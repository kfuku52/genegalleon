"""Measure held-out phase reuse in simulated linkage panels with known histories."""

import argparse
import random
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "support"))
import benchmark_wgd_phase_inheritance as simulation  # noqa: E402
import wgd_phase_trace as trace  # noqa: E402
from wgd_ancestral_linkage import write  # noqa: E402

PLANTED = ("phase_planted", "inherited_planted", "shared_subphase_planted")
TOTALS = ("phase_ogs", "positive_ogs", "zero_ogs", "negative_ogs", *trace.COUNTS, *("any_" + k for k in trace.COUNTS))


def fractions(row):
    """Pooled fractions use sums of the corresponding OG counts. No opportunities gives NA."""
    result = {}
    for prefix in ("", "any_"):
        reused = row[prefix + "reused_ogs"]
        for label, denominator in (
            ("positive", "positive_ogs"),
            ("positive_overlap", prefix + "positive_overlap_ogs"),
            ("positive_physical", prefix + "positive_physical_ogs"),
        ):
            n = row[denominator]
            result[f"{prefix}reused_of_{label}"] = reused / n if n else None
    return result


def simulate(args, scenario, index):
    # Use the original generator's independent seed schedule for paired comparisons.
    seed = random.Random(repr((args.seed, scenario, index))).getrandbits(63)
    draws_seed = random.Random(repr((seed, "permutations"))).getrandbits(63)
    with tempfile.TemporaryDirectory() as tmp:
        panel = Path(tmp) / "panel"
        parameters = simulation.generate(panel, scenario, seed)
        audit = SimpleNamespace(panel=panel, out=Path(tmp) / "trace", seed=draws_seed, permutations=args.permutations)
        rows = {r["branch_id"]: r for r in trace.run(audit)}
    focal = rows["focal"]
    stem = rows.get("stem", {})
    truth = dict(zip(PLANTED, simulation.SCENARIOS[scenario], strict=True))
    return dict(
        scenario=scenario,
        replicate=index + 1,
        master_seed=args.seed,
        seed=seed,
        permutation_seed=focal.pop("seed"),
        **truth,
        **parameters,
        stem_phase_supported=stem.get("phase_supported"),
        stem_phase_panel_p=stem.get("phase_panel_p"),
        stem_phase_ogs=stem.get("phase_ogs"),
        **focal,
        **fractions(focal),
    )


def summarize(rows):
    first = rows[0]
    pooled = {key: sum(row[key] for row in rows) for key in TOTALS}
    return dict(
        scenario=first["scenario"],
        replicates=len(rows),
        master_seed=first["master_seed"],
        permutations=first["permutations"],
        **{key: first[key] for key in PLANTED},
        focal_tested=sum(row["phase_p"] is not None for row in rows),
        focal_supported=sum(row["phase_supported"] for row in rows),
        with_ancestor=sum(row["ancestors"] > 0 for row in rows),
        with_tested_ancestor=sum(row["tested_ancestors"] > 0 for row in rows),
        with_supported_ancestor=sum(row["supported_ancestors"] > 0 for row in rows),
        both_supported=sum(bool(row["phase_supported"] and row["supported_ancestors"]) for row in rows),
        with_positive=sum(row["positive_ogs"] > 0 for row in rows),
        with_positive_overlap=sum(row["positive_overlap_ogs"] > 0 for row in rows),
        with_positive_physical=sum(row["positive_physical_ogs"] > 0 for row in rows),
        **pooled,
        **fractions(pooled),
    )


def run(args):
    if min(args.replicates, args.permutations) <= 0:
        raise ValueError("replicates and permutations must be positive")
    args.out.mkdir(parents=True)
    with (
        (args.out / "replicates.tsv").open("x", encoding="utf-8") as raw,
        (args.out / "summary.tsv").open("x", encoding="utf-8") as summary,
    ):
        for j, scenario in enumerate(simulation.SCENARIOS):
            rows = []
            for i in range(args.replicates):
                row = simulate(args, scenario, i)
                if not i and not j:
                    write(raw, *row)
                write(raw, *row.values())
                rows.append(row)
            metrics = summarize(rows)
            if not j:
                write(summary, *metrics)
            write(summary, *metrics.values())
            raw.flush()
            summary.flush()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--out", type=Path, required=True, help="new directory for replicates.tsv and summary.tsv")
    parser.add_argument("--seed", type=int, default=17, help="master seed for independent panels")
    parser.add_argument("--replicates", type=int, default=3, help="positive number of panels per scenario")
    parser.add_argument("--permutations", type=int, default=199, help="positive number of linked phase draws")
    args = parser.parse_args(argv)
    try:
        run(args)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
