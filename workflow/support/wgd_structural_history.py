"""Opt-in diagnostic of shared copy phase and polarized chromosome junctions."""

import argparse
import json
import sys
import tempfile
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parent))
import wgd_ancestral_linkage as producer
import wgd_multiway as multi
import wgd_rearrangements as rearr
from wgd_ancestral_linkage import write
from wgd_region_mixture import Calibration, Region

DEFAULTS = SimpleNamespace(window=24, min_anchors=3, max_gap=8)


def rows(panel, name, required):
    table = producer.table(panel / f"{name}.tsv")
    header = next(table)
    if not set(required.split()) <= set(header):
        raise ValueError(f"{name}: expected {required}")
    for values in table:
        yield dict(zip(header, values, strict=True))


def read_panel(panel):
    members, multiple, train = producer.read_members(panel / "MCL_Orthogroups.tsv")
    branches = producer.read_branches(panel / "hierarchy_branches.tsv", members.keys())
    if not branches or any(group == members.keys() for group in branches.values()):
        raise ValueError("expected non-root branches")
    annotations = {r["branch_id"]: r for r in rows(panel, "hierarchy_branches", "branch_id")}
    summaries = {}
    for row in rows(panel, "branches", "branch_id status daughter_a daughter_b outgroup shared_regions shuffle_seed"):
        b = row["branch_id"]
        if b not in branches or b in summaries or row["shuffle_seed"] != "NA":
            raise ValueError(f"{b}: unknown, duplicate or shuffled producer branch")
        ref = row["outgroup"]
        if ref != "NA" and (ref not in members or ref in branches[b]):
            raise ValueError(f"{b}: invalid outgroup")
        children = producer.daughters(branches[b], branches)
        expected = children if len(children) == 2 else ["NA", "NA"]
        if expected != [row["daughter_a"], row["daughter_b"]]:
            raise ValueError(f"{b}: inconsistent daughters")
        if (len(branches[b]) == 1) != (row["status"] == "terminal"):
            raise ValueError(f"{b}: inconsistent terminal status")
        inactive = {"terminal", "unresolved_daughters", "missing_daughter_train", "no_usable_outgroup"}
        active = {"tested", "no_shared_prediction", "unidentifiable"}
        if row["status"] not in (inactive if ref == "NA" else active):
            raise ValueError(f"{b}: inconsistent producer status")
        if int(row["shared_regions"]) < 0 or (ref == "NA" and int(row["shared_regions"])):
            raise ValueError(f"{b}: invalid shared region count")
        summaries[b] = row
    regions, links = defaultdict(dict), defaultdict(set)
    for row in rows(panel, "regions", "branch_id region_id outgroup chrom start end anchors intervals"):
        b, rid = row["branch_id"], producer.identifier(row["region_id"])
        if b not in summaries or rid in regions[b] or row["outgroup"] != summaries[b]["outgroup"]:
            raise ValueError(f"{b}/{rid}: invalid region or reference")
        regions[b][rid] = row
    for row in rows(panel, "linkage", "branch_id region_id species copy_id og_id gene_id role"):
        b, rid = row["branch_id"], row["region_id"]
        key = (rid, row["species"], row["copy_id"], row["og_id"], row["gene_id"], row["role"])
        if rid not in regions.get(b, {}) or key in links[b]:
            raise ValueError(f"{b}/{rid}: orphan or duplicate link")
        links[b].add(key)
    if not (panel / "bed").is_dir():
        raise ValueError("missing bed directory")
    genomes = {}
    for s in sorted(members):
        path = panel / "bed" / f"{s}.bed"
        if path.exists():
            genomes[s] = producer.genome(path, members.pop(s), multiple[s], train, DEFAULTS)
    return branches, annotations, summaries, regions, links, genomes


@dataclass
class Window:
    chrom: str
    order: dict
    blocks: list
    match: multi.Match
    region: Region | None = None


def projections(records, links, groups, ref, genomes, shared):
    """Reconcile producer predictions with genes, roles and coordinates before scoring."""
    predictions = defaultdict(dict)
    for side, group in enumerate(groups):
        for species in sorted(group & genomes.keys()):
            for block in producer.project(ref, genomes[species], DEFAULTS):
                copy = f"{block.chrom}:{block.start}-{block.end}"
                predictions[str(block.region)][species, copy] = (side, block)
    if set(records) != {str(w.region) for w in ref.windows}:
        raise ValueError("missing or unknown reference window")
    windows = {}
    for w in ref.windows:
        rid = str(w.region)
        row = records[rid]
        span = (row["chrom"], int(row["start"]), int(row["end"]), int(row["anchors"]))
        if span != (w.chrom, w.start, w.end, w.anchors):
            raise ValueError(f"{rid}: reference interval mismatch")
        order = {g.og: g.start for g in producer.inside(ref.train, w) if ref.train_region.get(g.og) == w.region}
        details = json.loads(row["intervals"])
        if not isinstance(details, list):
            raise ValueError(f"{rid}: expected intervals array")
        blocks = []
        bilateral = len({side for side, _ in predictions[rid].values()}) == 2
        for item in details:
            if not isinstance(item, list) or len(item) != 4:
                raise ValueError(f"{rid}: invalid interval entry")
            s, copy, anchors, hits = item
            if not isinstance(s, str) or not isinstance(copy, str) or type(anchors) is not int or type(hits) is not int:
                raise ValueError(f"{rid}: invalid interval fields")
            prediction = predictions[rid].pop((s, copy), None)
            if prediction is None:
                raise ValueError(f"{rid}: unknown or duplicate projection {s} {copy}")
            side, block = prediction
            x = multi.Block(s, side, copy, block.chrom, block.start, block.end)
            blocks.append(x)
            # project() counts anchors in the run, but evaluate() links all
            # matching genes in its span, including overlaps across a gap.
            for role in ("train", "test"):
                for g in producer.inside(getattr(genomes[s], role), x):
                    if getattr(ref, role + "_region").get(g.og) != w.region:
                        continue
                    getattr(x, role).add(g.og)
                    if bilateral:
                        key = (rid, s, copy, g.og, g.name, role)
                        if key not in links:
                            raise ValueError(f"{rid}: missing or inconsistent link {key}")
                        links.remove(key)
            if anchors != block.anchors or hits != len(x.test):
                raise ValueError(f"{rid}: inconsistent anchor or hit count")
        if predictions[rid]:
            raise ValueError(f"{rid}: missing projection")
        windows[rid] = Window(w.chrom, order, blocks, multi.match(blocks, order, tuple(map(len, groups))))
    if links or sum(len({x.side for x in w.blocks}) == 2 for w in windows.values()) != int(shared):
        raise ValueError("unexpected linkage record or incorrect shared region count")
    return windows


def analyze_branch(args, b, groups, ref, windows, genomes, maps, output):
    regions, matching, junctions = output
    calibration = Calibration(args.seed, b, args.permutations)
    supports = []
    for w in windows.values():
        w.region = calibration.add(w.chrom, w.match)
        if w.region and w.region.ratio > 1:
            supports.append({(x.species, x.chrom) for x in w.match.used})
    summary = calibration.summary()
    summary.update(
        phase_ogs=sum(len(w.match.ogs) for w in windows.values() if w.region),
        local_ogs=sum(w.match.local_n for w in windows.values()),
        local_score=sum(w.match.local for w in windows.values()),
        concentrated=int(bool(supports and set.intersection(*supports))),
    )
    for rid, w in windows.items():
        m, r = w.match, w.region
        status = "informative" if r else "constant_or_missing" if m.used else "no_resolved_contrast"
        write(
            regions,
            b,
            rid,
            w.chrom,
            status,
            len(m.grid),
            m.quality,
            m.local_n,
            m.local,
            len(m.ogs) if r else 0,
            ",".join(m.ogs) if r else "",
            r.observed if r else None,
            r.p if r else None,
            r.ratio if r else None,
            r.posterior if r else None,
        )
        for x in w.blocks:
            state = "resolved" if m.margins[x] else "ambiguous_or_unmatched"
            write(
                matching,
                b,
                rid,
                x.side,
                x.species,
                x.copy,
                m.ids[x],
                m.margins[x],
                state,
                m.used.get(x),
                ",".join(sorted(x.train)),
                ",".join(sorted(x.test)),
            )
    outside = {s: index for s, index in maps.items() if not any(s in group for group in groups)}
    events = list(rearr.junctions(windows, genomes, outside, groups, ref, DEFAULTS.max_gap)) if windows else []
    for event in events:
        write(junctions, b, *event)
    summary.update(rearr.summary(events))
    return summary


def assess(row):
    """A single primary test. Structural observations qualify, never multiply, evidence."""
    if row["status"] != "tested":
        return "unresolved"
    if row["concentrated"] or row["chromosomes"] < 2:
        return "concentrated"
    if row["panel_p"] > 0.05:
        return "no_distributed_support"
    if row["lineage_specific"]:
        return "shared_phase_discordant_structure"
    if row["matched_joins"]:
        return "shared_phase_polarized"
    return "shared_phase_timing_unresolved"


def run(args):
    if args.permutations <= 0:
        raise ValueError("permutations must be positive")
    if args.out.exists():
        raise ValueError(f"output already exists: {args.out}")
    with tempfile.TemporaryDirectory() as tmp:
        dest = Path(tmp)
        results = analyze(args, dest)
        args.out.mkdir(parents=True)
        for path in dest.iterdir():
            with path.open("rb") as source, (args.out / path.name).open("xb") as target:
                while data := source.read(65536):
                    target.write(data)
    return results


def analyze(args, dest):
    branches, annotations, summaries, regions, links, genomes = read_panel(args.panel)
    maps = {s: rearr.reference_map(g) for s, g in genomes.items()}

    def create(name):
        return (dest / f"{name}.tsv").open("x", encoding="utf-8")

    results = []
    with create("regions") as reg, create("matching") as matches, create("junctions") as joins:
        write(
            reg,
            "branch_id",
            "region_id",
            "chrom",
            "status",
            "phases",
            "quality",
            "local_ogs",
            "local_score",
            "phase_ogs",
            "test_ogs",
            "phase_score",
            "conditional_p",
            "likelihood_ratio",
            "posterior_shared",
        )
        write(
            matches,
            "branch_id",
            "region_id",
            "daughter",
            "species",
            "copy_id",
            "group_id",
            "margin",
            "status",
            "scored_phase",
            "train_ogs",
            "test_ogs",
        )
        write(joins, "branch_id", *rearr.Junction._fields)
        for b, group in branches.items():
            src = summaries.get(b, {})
            meta = annotations[b]
            ref = src.get("outgroup", "NA")
            groups = [branches[s] for s in producer.daughters(group, branches)]
            windows = {}
            if len(group) == 1:
                status = "terminal"
            elif not src:
                status = "missing_producer"
            elif len(groups) != 2 or set.union(*groups) != group:
                status = "unresolved_daughters"
            elif not all(g & genomes.keys() for g in groups) or src["status"] == "missing_daughter_train":
                status = "missing_daughter"
            elif ref not in genomes:
                status = "missing_outgroup" if ref != "NA" else src["status"]
            elif group - genomes.keys() - set(src.get("missing_beds", "").split(",")):
                status = "missing_bed"
            else:
                windows = projections(regions[b], links[b], groups, genomes[ref], genomes, src["shared_regions"])
                status = "tested"
            if ref == "NA" and regions[b]:
                raise ValueError(f"{b}: windows without a reference")
            report = analyze_branch(args, b, groups, ref, windows, genomes, maps, (reg, matches, joins))
            if status == "tested" and not report["informative_regions"]:
                status = "unidentifiable"
            results.append(
                dict(
                    branch_id=b,
                    status=status,
                    baseline_assessment=meta.get("assessment"),
                    baseline_primary_assessment=meta.get("primary_assessment"),
                    missing_beds=",".join(sorted(group - genomes.keys())),
                    producer_status=src.get("status"),
                    linkage_panel_p=src.get("panel_p"),
                    daughter_a=src.get("daughter_a"),
                    daughter_b=src.get("daughter_b"),
                    outgroup=ref,
                    seed=args.seed,
                    permutations=args.permutations,
                    **report,
                )
            )
    # Bonferroni over all permutation-informative branches, including nested ones.
    tests = sum(row["robust_p"] is not None for row in results)
    with create("branches") as out:
        for i, row in enumerate(results):
            row["panel_p"] = min(1.0, tests * row["robust_p"]) if row["robust_p"] is not None else None
            row["assessment"] = assess(row)
            if not i:
                write(out, *row)
            write(out, *row.values())
    return results


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", type=Path, required=True, help="directory of original linkage inputs and outputs")
    parser.add_argument("--out", type=Path, required=True, help="new output directory")
    parser.add_argument("--seed", type=int, default=17)
    parser.add_argument("--permutations", type=int, default=199)
    args = parser.parse_args(argv)
    try:
        run(args)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
