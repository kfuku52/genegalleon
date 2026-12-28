"""Test label-invariant retention association of both daughters with their immediate sister."""

import argparse
import shutil
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import wgd_paired_retention as paired
import wgd_phase_inheritance as inheritance
from wgd_ancestral_linkage import inside, write
from wgd_phase_inheritance import compact, history

ASSAYS = ("as", "bs")
REGION_COLUMNS = (
    "branch_id parent_id assay daughter_id sister_id outgroup region_id chrom start end "
    "mapping_status assignments profiles physical reason observed reversed score og_count ogs"
).split()


def context(b, branches, species, summaries, genomes):
    """Resolve the immediate binary splits before considering any test scores."""
    parent, sister = inheritance.sister_clade(b, branches, species)
    src = summaries[b]
    ref = summaries[parent]["outgroup"] if parent is not None else None
    reason = None
    if len(branches[b]) == 1:
        reason = "terminal"
    elif src["status"] == "unresolved_daughters":
        reason = "unresolved_daughters"
    elif parent is None:
        reason = "no_explicit_parent"
    elif sister is None:
        reason = "unresolved_parent"
    elif not branches[sister] & genomes.keys():
        reason = "missing_sister_bed"
    elif not any(genomes[s].train for s in branches[sister] & genomes.keys()):
        reason = "missing_sister_train"
    elif ref == "NA":
        reason = "no_parent_reference"
    return dict(
        branch_id=b,
        daughter_a=src["daughter_a"],
        daughter_b=src["daughter_b"],
        parent_id=parent,
        sister_id=sister,
        focal_outgroup=src["outgroup"],
        parent_outgroup=ref,
    ), reason


def historical(phase, permutations):
    """Keep the unadjusted historical robust tail separate from its distribution gate."""
    defined = phase is not None and phase["phase_p"] is not None
    distributed = defined and phase["phase_chromosomes"] >= 2 and not phase["phase_concentrated"]
    values = ("regions", "chromosomes", "concentrated", "ogs", "score", "p")
    return dict(
        status=phase["status"] if phase else None,
        distributed=int(distributed),
        p_floor=1 / (1 + permutations) if defined else None,
        **{k: phase["phase_" + k] if phase else None for k in values},
    )


def write_region(out, info, assay, child, span, plan, result):
    physical = result.physical | {(info["parent_outgroup"], span.chrom)} if result.score is not None else set()
    write(
        out,
        info["branch_id"],
        info["parent_id"],
        assay,
        child,
        info["sister_id"],
        info["parent_outgroup"],
        span.region,
        span.chrom,
        span.start,
        span.end,
        plan.reason,
        compact(plan.assignments),
        compact(result.profiles),
        compact(sorted(physical)),
        result.reason,
        *(v / paired.SCALE if v is not None else None for v in (result.observed, result.reverse, result.score)),
        len(result.ogs),
        ",".join(result.ogs),
    )


def assay_report(args, records, reference, counts, trained, ogs, unavailable=None):
    if not records and len(counts) == 1:
        unavailable = next(iter(counts))
    report = paired.summarize(records, reference, args.seed, args.permutations, unavailable)
    report["chromosome_scores"] = compact(report["chromosome_scores"])
    if report["worst_drop"] is not None:
        report["worst_drop"] = compact(report["worst_drop"])
    report.update(region_counts=compact(counts), trained_regions=trained, ogs=ogs)
    return report


def project(args, info, branches, reference, windows, out):
    """Reuse the parent's physical projections. Only raw_phase uses its fitted copy labels."""
    reports = {}
    sister = branches[info["sister_id"]]
    for assay, child in zip(ASSAYS, (info["daughter_a"], info["daughter_b"]), strict=True):
        counts = Counter()
        trained = ogs = 0
        records = []
        for span in reference.windows:
            w = windows[str(span.region)]
            plan = paired.fit(w, branches[child], sister)
            positions = {
                g.og: g.start for g in inside(reference.test, span) if reference.test_region.get(g.og) == span.region
            }
            result = paired.evaluate(plan, w.order, positions)
            write_region(out, info, assay, child, span, plan, result)
            counts[result.reason] += 1
            trained += bool(plan.pairs)
            if result.score is not None:
                records.append((span.chrom, result.physical, result.score))
                ogs += len(result.ogs)
        reports[assay] = assay_report(args, records, info["parent_outgroup"], counts, trained, ogs)
    return reports


def conclude(row, unavailable):
    """Intersection-union test followed by a single all-internal-branch correction."""
    old = ("focal", "parent")
    blocked = [k for k in old if not row[k + "_distributed"]]
    blocked.extend(k for k in ASSAYS if not row[k + "_eligible"])
    p = floor = panel_p = panel_floor = None
    if unavailable:
        status = reason = unavailable
    elif blocked:
        concentrated = any(row[k + "_concentrated"] or (k in old and row[k + "_p"] is not None) for k in blocked)
        status = "concentrated" if concentrated else "unidentifiable"
        reason = ",".join(blocked)
    else:
        p = max(row[k + "_p"] for k in (*old, *ASSAYS))
        floor = max(row[k + "_p_floor"] for k in (*old, *ASSAYS))
        panel_p = min(1.0, row["tests"] * p)
        panel_floor = min(1.0, row["tests"] * floor)
        positive = all(row[k + "_min_remaining_score"] > 0 for k in ASSAYS)
        status = "tested" if positive else "no_distributed_agreement"
        reason = ",".join(k for k in (*old, *ASSAYS) if row[k + "_p"] == p)
    row.update(
        status=status,
        reason=reason,
        eligible=int(p is not None),
        p_floor=floor,
        p=p,
        panel_floor=panel_floor,
        panel_p=panel_p,
        supported=int(status == "tested" and panel_p <= 0.05),
    )


def analyze(args, out):
    branches, species, summaries, regions, links, genomes = inheritance.read_panel(args.panel)
    tests = sum(len(group) > 1 for group in branches.values())
    contexts = {}
    requests = defaultdict(list)
    for b in branches:
        info, unavailable = context(b, branches, species, summaries, genomes)
        contexts[b] = info, unavailable
        if not unavailable:
            requests[info["parent_id"]].append(info)

    # Reconcile and calibrate every historical branch exactly once. A parent's
    # projections can serve both its children, regardless of hierarchy row order.
    phases, reports = {}, {}
    for b, src in summaries.items():
        ref = src["outgroup"]
        windows = {}
        if ref != "NA":
            groups = [branches[src[k]] for k in ("daughter_a", "daughter_b")]
            windows = history.projections(
                regions[b], links[b].copy(), groups, genomes[ref], genomes, src["shared_regions"]
            )
        phases[b] = inheritance.raw_phase(args, b, windows, src["status"])
        for info in requests[b]:
            reports[info["branch_id"]] = project(args, info, branches, genomes[ref], windows, out)

    rows = []
    for b, (info, unavailable) in contexts.items():
        row = dict(**info, seed=args.seed, permutations=args.permutations, tests=tests)
        for prefix, phase in (("focal", phases[b]), ("parent", phases.get(info["parent_id"]))):
            row.update({f"{prefix}_{k}": v for k, v in historical(phase, args.permutations).items()})
        for key in ASSAYS:
            report = reports[b][key] if not unavailable else assay_report(args, [], None, {}, 0, 0, unavailable)
            row.update({f"{key}_{k}": v for k, v in report.items()})
        conclude(row, unavailable)
        rows.append(row)
    return rows


def run(args):
    if args.permutations <= 0:
        raise ValueError("permutations must be positive")
    if args.out.exists():
        raise ValueError(f"output already exists: {args.out}")
    with tempfile.TemporaryFile("w+", encoding="utf-8") as regions:
        write(regions, *REGION_COLUMNS)
        rows = analyze(args, regions)
        args.out.mkdir(parents=True)
        with (args.out / "branches.tsv").open("x", encoding="utf-8") as out:
            write(out, *rows[0])
            for row in rows:
                write(out, *row.values())
        regions.seek(0)
        with (args.out / "regions.tsv").open("x", encoding="utf-8") as out:
            shutil.copyfileobj(regions, out)
    return rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--panel", type=Path, required=True, help="original default unshuffled ancestral linkage panel")
    parser.add_argument("--out", type=Path, required=True, help="new directory for branches.tsv and regions.tsv")
    parser.add_argument("--seed", type=int, default=17, help="randomization seed")
    parser.add_argument("--permutations", type=int, default=199, help="positive number of sampled draws")
    args = parser.parse_args(argv)
    try:
        run(args)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
