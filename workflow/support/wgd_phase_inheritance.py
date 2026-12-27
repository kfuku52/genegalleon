"""Compare frozen daughter copy phase with the immediate sister, using held-out OGs."""

import argparse
import json
import os
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parent))
import wgd_ancestral_linkage as producer
import wgd_phase_contrasts as contrasts
import wgd_phase_order as order
import wgd_structural_history as history
from wgd_ancestral_linkage import write

CLAIMS = ("inherited", "residual")


def compact(value):
    return json.dumps(value, separators=(",", ":"), sort_keys=True)


def reconcile(source, rows, regional=False):
    """Check the deterministic producer result independent of TSV row order."""
    source.seek(0)
    header = source.readline().rstrip("\n").split("\t")
    count = 0
    for line in source:
        fields = line.rstrip("\n").split("\t")
        key = tuple(fields[:2]) if regional else fields[0]
        if key not in rows:
            raise ValueError(f"{key}: missing producer record")
        for column, value in zip(header, fields, strict=True):
            # history.projections validates interval contents and individual links.
            if column != "intervals" and rows[key].get(column) != value:
                raise ValueError(f"{key}: inconsistent producer {column}")
        count += 1
    if count != len(rows):
        raise ValueError("unexpected producer records")


def read_panel(panel):
    branches, _, summaries, regions, links, genomes = history.read_panel(panel)
    species = set(next(producer.table(panel / "MCL_Orthogroups.tsv"))[1:])
    missing = ",".join(sorted(species - genomes.keys()))
    if any(row.get("missing_beds") != missing for row in summaries.values()):
        raise ValueError("producer missing_beds does not match the panel BED files")
    # Include missing placements and replay the training-only reference choice.
    inputs = {s: genomes.get(s) for s in sorted(species)}
    defaults = SimpleNamespace(**vars(history.DEFAULTS), shuffle_seed=None)
    with (
        tempfile.TemporaryFile("w+", encoding="utf-8") as manifest,
        tempfile.TemporaryFile("w+", encoding="utf-8") as windows,
        open(os.devnull, "w", encoding="utf-8") as discard,
    ):
        producer.analyze(defaults, branches, inputs, manifest, windows, discard)
        reconcile(manifest, summaries)
        reconcile(windows, {(b, rid): row for b, table in regions.items() for rid, row in table.items()}, True)
    return branches, species, summaries, regions, links, genomes


def sister_clade(branch, branches, species):
    """Require an exact binary split at the smallest enclosing clade or implicit root."""
    group = branches[branch]
    parent = min((b for b, clade in branches.items() if group < clade), key=lambda b: len(branches[b]), default=None)
    enclosing = branches.get(parent, species)
    children = producer.daughters(enclosing, branches)
    if len(children) != 2 or set.union(*(branches[b] for b in children)) != enclosing:
        return parent, None
    return parent, next(b for b in children if b != branch)


def project(species, genome, reference):
    blocks = defaultdict(list)
    for span in producer.project(reference, genome, history.DEFAULTS):
        copy = f"{span.chrom}:{span.start}-{span.end}"
        block = history.multi.Block(species, 2, copy, span.chrom, span.start, span.end)
        block.train = {
            g.og for g in producer.inside(genome.train, span) if reference.train_region.get(g.og) == span.region
        }
        blocks[str(span.region)].append(block)
    return {rid: sorted(group, key=lambda x: x.copy) for rid, group in blocks.items()}


def choose_sister(candidates, windows, genomes, reference, by_window=None):
    """Choose once per branch without looking at any held-out retention."""
    ranks = {}
    chosen, projections = None, {}
    for species in sorted(candidates):
        blocks = project(species, genomes[species], reference)
        if by_window is not None:
            for rid, tracks in blocks.items():
                by_window[rid][species] = tracks
        multi = [rid for rid, group in blocks.items() if contrasts.homologous(group, windows[rid].order)]
        ranks[species] = (
            len({windows[rid].chrom for rid in multi}),
            len(multi),
            len({windows[rid].chrom for rid in blocks}),
            len(blocks),
            sum(len(set.union(*(x.train for x in group))) for group in blocks.values()),
        )
        if chosen is None or ranks[species] > ranks[chosen]:
            chosen, projections = species, blocks
    return chosen, projections, ranks


def select(branch, branches, species, genomes, ref, windows, by_window=None):
    parent, sister = sister_clade(branch, branches, species)
    taxa = branches.get(sister, set())
    candidates = taxa - {ref}
    available = {s for s in candidates if s in genomes and genomes[s].train}
    chosen, projections, ranks = None, {}, {}
    if not sister:
        reason = "unresolved_parent" if parent else "unresolved_root"
    elif not windows:
        reason = "no_reference_windows"
    elif not candidates:
        reason = "reference_only_sister"
    elif not candidates & genomes.keys():
        reason = "missing_sister_bed"
    elif not available:
        reason = "missing_sister_train"
    else:
        chosen, projections, ranks = choose_sister(available, windows, genomes, genomes[ref], by_window)
        reason = None if projections else "no_projection"
    return dict(
        parent_id=parent,
        root_child=int(parent is None),
        sister_id=sister,
        sister_taxa=",".join(sorted(taxa)),
        reference_in_sister=int(ref in taxa),
        sister_missing_beds=",".join(sorted(taxa - genomes.keys())),
        sister_taxon=chosen,
        sister_ranks=compact(ranks),
        sister_reason=reason,
    ), projections


def raw_phase(args, branch, windows, status):
    """Reproduce the structural-history primary test, including its concentration gate."""
    calibration = history.Calibration(args.seed, branch, args.permutations)
    supports = []
    for w in windows.values():
        w.region = calibration.add(w.chrom, w.match)
        if w.region and w.region.ratio > 1:
            supports.append({(x.species, x.chrom) for x in w.match.used})
    report = calibration.summary()
    if windows:
        status = "tested" if report["informative_regions"] else "unidentifiable"
    elif status == "missing_daughter_train":
        status = "missing_daughter"
    return dict(
        status=status,
        phase_regions=report["informative_regions"],
        phase_chromosomes=report["chromosomes"],
        phase_concentrated=int(bool(supports and set.intersection(*supports))),
        phase_ogs=sum(len(w.match.ogs) for w in windows.values() if w.region),
        phase_score=report["phase_score"],
        phase_eligible=int(report["robust_p"] is not None),
        phase_p=report["robust_p"],
    )


def evaluate(w, span, reference, tracks, genomes, unavailable, plan=None):
    fit = contrasts.Alignment([], unavailable) if unavailable else contrasts.align(w, tracks)
    # Attach sister test data only after the complete training fit is frozen.
    extra = plan.pairs[2] if plan and plan.pairs else ()
    for x in dict.fromkeys([*tracks, *extra]):
        x.test = {
            g.og for g in producer.inside(genomes[x.species].test, x) if reference.test_region.get(g.og) == span.region
        }
    positions = {
        g.og: g.start for g in producer.inside(reference.test, span) if reference.test_region.get(g.og) == span.region
    }
    tests = dict(
        inherited=contrasts.inherited(w, fit, positions),
        residual=contrasts.residual(w, fit, positions),
    )
    if plan is not None:
        tests["order"] = order.evaluate(plan, positions)
    return fit, tests


REGION_COLUMNS = (
    "branch_id region_id chrom start end outgroup sister_id sister_taxon phase_count phase_score phase_ogs "
    "focal_copies sister_tracks sister_train sister_test mapping_status weights phase_to_track private_anchors"
).split()
TEST_COLUMNS = "reason strata cluster score og_count ogs".split()


def write_region(out, row, span, w, fit, tests):
    focal = sorted([x.side, x.species, x.copy, i] for x, i in w.match.used.items())
    fields = []
    for key in CLAIMS:
        test = tests[key]
        fields.extend([test.reason, compact(test.strata), test.cluster, test.score, len(test.ogs), ",".join(test.ogs)])
    write(
        out,
        row["branch_id"],
        span.region,
        span.chrom,
        span.start,
        span.end,
        row["outgroup"],
        row["sister_id"],
        row["sister_taxon"],
        len(w.match.grid),
        w.region.observed if w.region else None,
        ",".join(w.match.ogs) if w.region else "",
        compact(focal),
        compact([x.copy for x in fit.tracks]),
        compact([sorted(x.train) for x in fit.tracks]),
        compact([sorted(x.test) for x in fit.tracks]),
        fit.status,
        compact(fit.weights),
        compact(fit.labels),
        compact(fit.private_anchors),
        *fields,
        *order.fields(tests["order"]),
    )


def analyze_branch(args, b, panel, out):
    branches, species, summaries, regions, links, genomes = panel
    src = summaries[b]
    ref = src["outgroup"]
    windows = {}
    if ref != "NA":
        groups = [branches[src[key]] for key in ("daughter_a", "daughter_b")]
        windows = history.projections(regions[b], links[b], groups, genomes[ref], genomes, src["shared_regions"])
    phase = raw_phase(args, b, windows, src["status"])
    by_window = defaultdict(dict)
    sister, projections = select(b, branches, species, genomes, ref, windows, by_window)
    row = dict(
        branch_id=b,
        daughter_a=src["daughter_a"],
        daughter_b=src["daughter_b"],
        outgroup=ref,
        producer_status=src["status"],
        missing_beds=",".join(sorted(branches[b] - genomes.keys())),
        seed=args.seed,
        permutations=args.permutations,
        **phase,
        **sister,
    )
    results = []
    records = {key: [] for key in CLAIMS}
    for span in genomes[ref].windows if windows else ():
        rid = str(span.region)
        w = windows[rid]
        plan = order.choose(w, by_window[rid], sister["sister_reason"])
        fit, tests = evaluate(w, span, genomes[ref], projections.get(rid, []), genomes, row["sister_reason"], plan)
        results.append((span, w, fit, tests))
        physical = {(x.species, x.chrom) for x, i in w.match.used.items() if i in fit.labels}
        physical.update((x.species, x.chrom) for x in fit.tracks)
        for key in CLAIMS:
            records[key].append((rid, w.chrom, physical, tests[key]))

    counts = Counter(fit.status for _, _, fit, _ in results)
    row.update(
        reference_regions=len(windows),
        projected_regions=len(projections),
        single_track_regions=counts["single_observed_track"],
        mapped_regions=counts["mapped"],
        mapping_counts=compact(counts),
    )
    if projections and not row["mapped_regions"]:
        single = row["single_track_regions"] == len(projections)
        row["sister_reason"] = "single_observed_track" if single else "no_resolved_mapping"
    for key in CLAIMS:
        summary = contrasts.summarize(records[key], (args.seed, b, key), args.permutations, row["sister_reason"])
        row.update({f"{key}_{column}": value for column, value in summary.items()})
    comparisons = [(w.chrom, tests["order"]) for _, w, _, tests in results]
    row["order"] = order.summarize(comparisons, ref, args.seed, args.permutations, sister["sister_reason"])
    for result in results:
        write_region(out, row, *result)
    return row


def classify(row):
    if row["phase_p"] is None:
        return "unresolved", row["status"]
    if row["phase_concentrated"] or row["phase_chromosomes"] < 2:
        return "concentrated", "phase_chromosome_concentration"
    if not row["phase_supported"]:
        return "no_distributed_phase_support", "phase_panel_test"
    if row["inherited_supported"] and row["residual_supported"]:
        return "inherited_and_residual", "both_contrasts_supported"
    if row["inherited_supported"]:
        return "inherited_phase", "shared_with_sister"
    if row["residual_supported"]:
        return "conditional_residual", "older_sharing_unconfirmed"
    if row["sister_reason"] == "single_observed_track":
        return "phase_single_track", row["sister_reason"]
    return "phase_timing_unresolved", row["sister_reason"] or "contrasts_inconclusive"


def adjust(rows):
    phase_tests = sum(r["phase_p"] is not None for r in rows)
    # Reserve both claims even if one or both held-out contrasts are unavailable.
    claim_tests = 2 * sum(any(r[f"{key}_trained_regions"] for key in CLAIMS) for r in rows)
    for r in rows:
        r.update(phase_tests=phase_tests, claim_tests=claim_tests)
        for key in ("phase", *CLAIMS):
            p = r[key + "_p"]
            factor = phase_tests if key == "phase" else claim_tests
            adjusted = None if p is None else min(1.0, factor * p)
            r[key + "_panel_p"] = adjusted
            if key == "phase":
                distributed = r["phase_chromosomes"] >= 2 and not r["phase_concentrated"]
            else:
                floor = r[key + "_p_floor"]
                r[key + "_panel_floor"] = None if floor is None else min(1.0, factor * floor)
                distributed = r[key + "_reason"] == "tested"
            r[key + "_supported"] = int(distributed and adjusted is not None and adjusted <= 0.05)
        r["classification"], r["reason"] = classify(r)


def run(args):
    if args.permutations <= 0:
        raise ValueError("permutations must be positive")
    if args.out.exists():
        raise ValueError(f"output already exists: {args.out}")
    panel = read_panel(args.panel)
    with tempfile.TemporaryFile("w+", encoding="utf-8") as regions:
        write(
            regions,
            *REGION_COLUMNS,
            *(f"{key}_{col}" for key in CLAIMS for col in TEST_COLUMNS),
            *(f"order_{col}" for col in order.REGION_COLUMNS),
        )
        rows = [analyze_branch(args, b, panel, regions) for b in panel[0]]
        adjust(rows)
        internal = sum(len(group) > 1 for group in panel[0].values())
        for row in rows:
            order.adjust(row, internal)
        args.out.mkdir(parents=True)
        with (args.out / "branches.tsv").open("x", encoding="utf-8") as out:
            write(out, *rows[0])
            for row in rows:
                write(out, *row.values())
        regions.seek(0)
        with (args.out / "regions.tsv").open("x", encoding="utf-8") as out:
            while data := regions.read(65536):
                out.write(data)
    return rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--panel", type=Path, required=True, help="original unshuffled default ancestral linkage panel")
    parser.add_argument("--out", type=Path, required=True, help="new directory for branches.tsv and regions.tsv")
    parser.add_argument("--seed", type=int, default=17, help="permutation seed")
    parser.add_argument("--permutations", type=int, default=199, help="positive number of linked draws")
    args = parser.parse_args(argv)
    try:
        run(args)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
