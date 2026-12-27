"""Audit physical reuse of held-out phase evidence across strict branch ancestors."""

import argparse
import math
import sys
from collections import defaultdict
from itertools import combinations, product
from pathlib import Path
from typing import NamedTuple

sys.path.insert(0, str(Path(__file__).resolve().parent))
import wgd_phase_inheritance as phase
from wgd_ancestral_linkage import inside, is_train, write


class Gene(NamedTuple):
    side: int
    species: str
    gene: str
    copy: str
    phase: int


class Profile(NamedTuple):
    vector: tuple
    agreement: float


class Locus(NamedTuple):
    region: str
    score: float
    genes: tuple[Gene, ...]
    profiles: dict[str, Profile]


def dot(x, y):
    # Same precision as the original permutation statistic, including for cancellation.
    return round(math.fsum(a * b for a, b in zip(x, y, strict=True)), 12)


def decompose(rid, window, reference, genomes):
    """Replay multiway.contrast using only resolved copies in an informative window."""
    match = window.match
    width = len(match.grid)
    region = int(rid)
    copies = defaultdict(dict)
    for block, i in match.used.items():
        group = copies[block.side, block.species]
        if i in group:
            raise ValueError(f"{rid}: repeated phase within species")
        group[i] = block
    sizes = [sum(side == d for side, _ in copies) for d in (0, 1)]
    vectors = defaultdict(dict)
    genes = defaultdict(list)
    means = [defaultdict(lambda: [0.0] * width) for _ in sizes]
    seen = set()
    for (side, species), mapping in sorted(copies.items()):
        hits = defaultdict(list)
        for i, block in sorted(mapping.items()):
            found = set()
            for g in inside(genomes[species].test, block):
                if reference.test_region.get(g.og) != region:
                    continue
                if (species, g.name) in seen:
                    raise ValueError(f"{rid}: repeated test gene {species}/{g.name}")
                seen.add((species, g.name))
                found.add(g.og)
                hits[g.og].append(Gene(side, species, g.name, block.copy, i))
            if found != block.test:
                raise ValueError(f"{rid}: test genes disagree with {species}/{block.copy}")
        for og, present in hits.items():
            occupied = {g.phase for g in present}
            p = len(occupied) / len(mapping)
            if p == 1:
                continue
            norm = math.sqrt(len(occupied) * (1 - p)) * sizes[side]
            vector = [0.0] * width
            for i in mapping:
                vector[i] = ((i in occupied) - p) / norm
                means[side][og][i] += vector[i]
            vectors[og][species] = (side, tuple(vector))
            genes[og].extend(present)

    left, right = means
    if sorted(left.keys() & right.keys()) != match.ogs:
        raise ValueError(f"{rid}: inconsistent scored OGs")
    loci = {}
    for og in match.ogs:
        if is_train(og):
            raise ValueError(f"{rid}: training OG {og} in test")
        profiles = {s: Profile(v, dot(v, means[1 - side][og])) for s, (side, v) in vectors[og].items()}
        loci[og] = Locus(rid, dot(left[og], right[og]), tuple(sorted(genes[og])), profiles)
    check_sum(loci, window.region.observed, rid)
    return loci


def check_sum(loci, expected, label):
    # Each term and each informative window can round by half a unit in the last place.
    observed = math.fsum(record.score for record in loci.values())
    if not math.isclose(observed, expected, rel_tol=0, abs_tol=len(loci) * 1e-12):
        raise ValueError(f"{label}: inconsistent phase score {observed} vs {expected}")


def score_branch(args, b, panel):
    branches, _, summaries, regions, links, genomes = panel
    src = summaries[b]
    ref = src["outgroup"]
    windows = {}
    if ref != "NA":
        groups = [branches[src[key]] for key in ("daughter_a", "daughter_b")]
        windows = phase.history.projections(
            regions.pop(b), links.pop(b, set()), groups, genomes[ref], genomes, src["shared_regions"]
        )
    raw = phase.raw_phase(args, b, windows, src["status"])
    loci = {}
    for rid, window in windows.items():
        if window.region:
            loci.update(decompose(rid, window, genomes[ref], genomes))
    if len(loci) != raw["phase_ogs"]:
        raise ValueError(f"{b}: repeated scored OG")
    check_sum(loci, raw["phase_score"], b)
    row = dict(
        branch_id=b,
        daughter_a=src["daughter_a"],
        daughter_b=src["daughter_b"],
        outgroup=ref,
        seed=args.seed,
        permutations=args.permutations,
        **raw,
        positive_ogs=sum(x.score > 0 for x in loci.values()),
        zero_ogs=sum(x.score == 0 for x in loci.values()),
        negative_ogs=sum(x.score < 0 for x in loci.values()),
    )
    return row, loci


def screen(args):
    panel = phase.read_panel(args.panel)
    rows, loci = {}, {}
    for b in panel[0]:
        rows[b], loci[b] = score_branch(args, b, panel)
    # Only the original phase part of phase.adjust. No sister fits or claims.
    tests = sum(r["phase_p"] is not None for r in rows.values())
    for r in rows.values():
        p = r["phase_p"]
        adjusted = None if p is None else min(1.0, tests * p)
        distributed = r["phase_chromosomes"] >= 2 and not r["phase_concentrated"]
        r.update(
            phase_tests=tests,
            phase_panel_p=adjusted,
            phase_supported=int(distributed and adjusted is not None and adjusted <= 0.05),
        )
    return panel[0], rows, loci


def concordant(locus, *genes):
    """Each species supports the opposite mean, and every pair agrees in this fit."""
    profiles = [locus.profiles[g.species] for g in genes]
    return all(p.agreement > 0 for p in profiles) and all(
        dot(p.vector, q.vector) > 0 for p, q in combinations(profiles, 2)
    )


def witness(focal, ancestor, paired):
    """Find one signed triple on the anchored phase of the ancestral fit."""
    if not paired or focal.score <= 0 or ancestor.score <= 0:
        return None
    carriers = defaultdict(dict)
    for g in ancestor.genes:
        carriers[g.side, g.phase].setdefault(g.species, g)
    for (_, phase_id), (left, right) in paired.items():
        for (x, u), (y, v) in product(left.values(), right.values()):
            if not concordant(focal, x, y):
                continue
            for z in carriers[1 - u.side, phase_id].values():
                if concordant(ancestor, u, v, z):
                    return (x, y), (u, v, z)
    return None


class Overlap(NamedTuple):
    shared_a: int
    shared_b: int
    physical: int
    paired: int
    reused: int
    shared_genes: list
    witness: tuple | None


def compare(focal, ancestor):
    """Join by species and gene, testing phase equality separately within each fit."""
    # A physical key can bridge different references, intervals and local numbers.
    lookup = {(g.species, g.gene): g for g in ancestor.genes}
    shared = []
    groups = defaultdict(lambda: [{}, {}])
    for x in focal.genes:
        y = lookup.get((x.species, x.gene))
        if y is not None:
            shared.append((x, y))
            # One example per species is sufficient within this pair of local phases.
            groups[x.phase, y.phase][x.side].setdefault(x.species, (x, y))
    if len({y.side for _, y in shared}) > 1:
        raise ValueError("focal genes cross ancestral daughters")
    sides = {x.side for x, _ in shared}
    paired = {key: pair for key, pair in groups.items() if all(pair)}
    proof = witness(focal, ancestor, paired)
    return Overlap(
        int(0 in sides), int(1 in sides), int(len(sides) == 2), int(bool(paired)), int(bool(proof)), shared, proof
    )


COUNTS = ("overlap_ogs", "physical_ogs", "paired_ogs", "positive_overlap_ogs", "positive_physical_ogs", "reused_ogs")
LOCUS_COLUMNS = "row_type branch_id og_id region_id score genes profiles".split()
PAIR_COLUMNS = "ancestor_id ancestor_region_id ancestor_score ancestor_phase_supported".split() + list(Overlap._fields)


def comparisons(b, ancestors, rows, loci, out, details):
    # Keep OG sets for one focal branch only. A deeper ancestor can reuse the same OG.
    unions = {prefix + key: set() for prefix in ("", "any_") for key in COUNTS}
    focal = loci[b]
    for og, f in focal.items():
        write(
            details,
            "score",
            b,
            og,
            f.region,
            f.score,
            phase.compact(f.genes),
            phase.compact(f.profiles),
            *([None] * len(PAIR_COLUMNS)),
        )
    for a in ancestors:
        supported = rows[a]["phase_supported"]
        counts = dict.fromkeys(COUNTS, 0)
        for og in sorted(focal.keys() & loci[a].keys()):
            f, anc = focal[og], loci[a][og]
            match = compare(f, anc)
            positive = f.score > 0
            flags = (True, match.physical, match.paired, positive, positive and match.physical, match.reused)
            for key, flag in zip(COUNTS, flags, strict=True):
                if flag:
                    counts[key] += 1
                    unions["any_" + key].add(og)
                    if supported:
                        unions[key].add(og)
            write(
                details,
                "overlap",
                b,
                og,
                f.region,
                f.score,
                None,
                None,
                a,
                anc.region,
                anc.score,
                supported,
                *match[:5],
                phase.compact(match.shared_genes),
                phase.compact(match.witness) if match.witness else None,
            )
        write(
            out,
            b,
            a,
            rows[b]["phase_supported"],
            supported,
            len(focal),
            rows[b]["positive_ogs"],
            len(loci[a]),
            rows[a]["positive_ogs"],
            *counts.values(),
        )
    rows[b].update(
        ancestors=len(ancestors),
        tested_ancestors=sum(rows[a]["phase_p"] is not None for a in ancestors),
        supported_ancestors=sum(rows[a]["phase_supported"] for a in ancestors),
        **{key: len(group) for key, group in unions.items()},
    )


def run(args):
    if args.permutations <= 0:
        raise ValueError("permutations must be positive")
    if args.out.exists():
        raise ValueError(f"output already exists: {args.out}")
    branches, rows, loci = screen(args)
    args.out.mkdir(parents=True)
    with (
        (args.out / "branches.tsv").open("x", encoding="utf-8") as summary,
        (args.out / "comparisons.tsv").open("x", encoding="utf-8") as pairs,
        (args.out / "loci.tsv").open("x", encoding="utf-8") as details,
    ):
        write(
            pairs,
            "branch_id",
            "ancestor_id",
            "phase_supported",
            "ancestor_phase_supported",
            "phase_ogs",
            "positive_ogs",
            "ancestor_phase_ogs",
            "ancestor_positive_ogs",
            *COUNTS,
        )
        write(details, *LOCUS_COLUMNS, *PAIR_COLUMNS)
        for i, (b, group) in enumerate(branches.items()):
            ancestors = sorted((a for a in branches if group < branches[a]), key=lambda a: len(branches[a]))
            comparisons(b, ancestors, rows, loci, pairs, details)
            if not i:
                write(summary, *rows[b])
            write(summary, *rows[b].values())
    return list(rows.values())


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--panel", type=Path, required=True, help="original unshuffled default ancestral linkage panel")
    parser.add_argument(
        "--out", type=Path, required=True, help="new directory for branches.tsv, comparisons.tsv and loci.tsv"
    )
    parser.add_argument("--seed", type=int, default=17, help="phase permutation seed")
    parser.add_argument("--permutations", type=int, default=9999, help="positive number of linked phase draws")
    args = parser.parse_args(argv)
    try:
        run(args)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
