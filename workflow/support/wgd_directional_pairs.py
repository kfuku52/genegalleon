"""Physical opportunities and full-tree forks for directional enrichment."""

from collections import Counter, defaultdict
from dataclasses import dataclass, field
from typing import NamedTuple
from zipfile import ZipFile

if __package__:
    from . import wgd_quartet_inputs as inputs
    from .wgd_quartet_splits import FamilyTree
else:
    import wgd_quartet_inputs as inputs
    from wgd_quartet_splits import FamilyTree


class Pair(NamedTuple):
    # In lexicographic gene order, as in FamilyTree.tips.
    chrom1: str
    chrom2: str
    component: str
    competing: bool


@dataclass
class Panel:
    branches: list
    ogs: set
    genes: dict
    pairs: dict = field(default_factory=lambda: defaultdict(dict))
    coverage: dict = field(default_factory=lambda: defaultdict(Counter))
    missing: dict = field(default_factory=lambda: defaultdict(Counter))
    missing_beds: list = field(default_factory=list)
    missing_anchors: list = field(default_factory=list)
    empty_anchors: list = field(default_factory=list)


def collect(data, sp, families, bed_path, anchors):
    """Join all loci of a valid block, including genes outside the panel."""
    genes = data.genes
    counts = data.coverage[sp]
    counts["two_copy_ogs"] = sum(copies.get(sp) == 2 for copies in families.values())
    bed = inputs.positions(bed_path, sp, genes) if bed_path else None
    if bed is None:
        data.missing_beds.append(sp)
    if not anchors:
        data.missing_anchors.append(sp)
    elif anchors.stat().st_size == 0:
        data.empty_anchors.append(sp)
        anchors = None
    if not anchors or bed is None:
        counts["no_physical_input"] = counts["two_copy_ogs"]
    if not anchors:
        return

    parents = {}

    def root(gene):
        parents.setdefault(gene, gene)
        while parents[gene] != gene:
            parents[gene] = parents[parents[gene]]
            gene = parents[gene]
        return gene

    valid, rejected = set(), set()
    for links in inputs.blocks(anchors, sp, genes, bed):
        if bed is None:
            continue
        ok = inputs.valid_arms(links, bed)
        if not ok:
            counts["invalid_arms"] += 1
        # Different links in one block need not have any endpoints in common.
        leader = None
        for x, y in links:
            if ok:
                for gene in (x, y):
                    other = root(gene)
                    if leader is None:
                        leader = other
                    elif other != leader:
                        parents[max(leader, other)] = min(leader, other)
                        leader = min(leader, other)
            if x != y and x in genes and genes[x] == genes.get(y):
                og = genes[x][0]
                if families[og][sp] == 2:
                    (valid if ok else rejected).add(og)
    if bed is None:
        return

    # With exactly two full members, the OG uniquely identifies the pair.
    # Only potentially competing cases will need deferred output.
    components = {}
    first = {}
    observed = {}
    counts["missing_locus"] = counts["two_copy_ogs"]
    for gene, span in bed.items():
        if gene not in genes:
            continue
        og = genes[gene][0]
        if families[og][sp] != 2:
            continue
        if og not in first:
            first[og] = gene
            continue
        other = first.pop(og)
        counts["missing_locus"] -= 1
        if bed[other].chrom == span.chrom:
            counts["same_chrom"] += 1
            continue
        if og in valid:
            components[og] = root(gene)
            counts["physical_cases"] += 1
        elif og in rejected:
            counts["rejected_only"] += 1
            continue
        else:
            counts["physical_controls"] += 1
        x, y = sorted((gene, other))
        observed[og] = bed[x].chrom, bed[y].chrom
    sizes = Counter(components.values())
    for og, (cx, cy) in observed.items():
        component = components.get(og, "")
        data.pairs[og][sp] = Pair(cx, cy, component, sizes[component] > 1)


def read_panel(panel, anchors):
    species, families, genes = inputs.membership(panel / "MCL_Orthogroups.tsv")
    branches = inputs.read_branches(panel / "hierarchy_branches.tsv", species)
    beds = inputs.species_files(panel / "bed", ".bed", species)
    raw = inputs.species_files(anchors, ".anchors", species)
    if any(anchors.glob("*.anchors.gz")):
        raise ValueError("expected uncompressed self anchors")
    if not raw:
        raise ValueError("no self anchor files")
    data = Panel(branches, set(families), genes)
    for sp in sorted(species):
        collect(data, sp, families, beds.get(sp), raw.get(sp))
    if len(data.empty_anchors) == len(raw):
        raise ValueError("all self anchor files are empty")
    return data


class Fork(NamedTuple):
    clade: set
    arm_x: set
    arm_y: set
    binary: bool


def fork(tree, x, y, reference):
    """Project to species only AFTER checking every real tip for a third arm."""
    r = tree.paths[reference]
    px, py = tree.paths[x] ^ r, tree.paths[y] ^ r
    trunk, toward_x, toward_y = px & py, px & ~py, py & ~px
    clade, arm_x, arm_y = set(), set(), set()
    binary = True
    for sp, genes in tree.tips.items():
        for gene in genes:
            path = tree.paths[gene] ^ r
            # The smallest clade starts at the *end* of the common path.
            # Its first edge (incident on r) is shared even by sister tips.
            if (path & trunk) == trunk:
                clade.add(sp)
                if path & toward_x:
                    arm_x.add(sp)
                elif path & toward_y:
                    arm_y.add(sp)
                else:
                    binary = False
    return Fork(clade, arm_x, arm_y, binary)


class Observation(NamedTuple):
    branch_id: str
    species: str
    og_id: str
    daughter: str
    gene1: str
    gene2: str
    chrom1: str
    chrom2: str
    component: str
    reference: str
    opposite_species: int
    opposite_multi: int
    binary_fork: int
    sister_in_clade: int
    outside_in_clade: int
    opposite_in_clade: int
    opposite_x: int
    opposite_y: int
    hit: int
    strict_hit: int


def outgroup_order(branch, branches):
    """Prefer the most distant O taxa, then break ties by identifier.

    All O taxa of an ancestor precede the extra taxa in a descendant's O.
    Thus nested opportunities can reuse the very same orientation and fork.
    """
    above = [b.taxa for b in branches if branch.taxa < b.taxa]
    return sorted(branch.outside, key=lambda sp: (sum(sp in group for group in above), sp))


def score_family(data, binary, og, observed, tree):
    tips = tree.tips
    placed = set()
    forks = {}
    for branch, outgroups in binary:
        if branch.taxa.isdisjoint(observed):
            continue
        sister = not branch.sister.isdisjoint(tips)
        reference = next((tips[s][0] for s in outgroups if s in tips), None)
        for side, group, opposite in (("left", branch.left, branch.right), ("right", branch.right, branch.left)):
            focal = group.intersection(observed)
            if not focal:
                continue
            represented = opposite.intersection(tips)
            if not (represented and sister and reference):
                for sp in focal:
                    missing = data.missing[branch.branch_id, sp]
                    missing["missing_opposite"] += not represented
                    missing["missing_sister"] += not sister
                    missing["missing_outgroup"] += reference is None
                continue
            multi = sum(len(tips[t]) > 1 for t in represented)
            for sp in sorted(focal):
                pair = observed[sp]
                x, y = tips[sp]
                key = sp, reference
                if key not in forks:
                    forks[key] = fork(tree, x, y, reference)
                c, arm_x, arm_y, binary_fork = forks[key]
                has_s = not c.isdisjoint(branch.sister)
                has_o = not c.isdisjoint(branch.outside)
                has_opp = not c.isdisjoint(opposite)
                on_x = not arm_x.isdisjoint(opposite)
                on_y = not arm_y.isdisjoint(opposite)
                hit = binary_fork and not has_s and not has_o and has_opp
                if hit:
                    if sp in placed:
                        raise ValueError(f"{og}: multiple placements for {sp}")
                    placed.add(sp)
                yield (
                    pair.competing,
                    Observation(
                        branch.branch_id,
                        sp,
                        og,
                        side,
                        x,
                        y,
                        pair.chrom1,
                        pair.chrom2,
                        pair.component,
                        reference,
                        len(represented),
                        multi,
                        int(binary_fork),
                        int(has_s),
                        int(has_o),
                        int(has_opp),
                        int(on_x),
                        int(on_y),
                        int(hit),
                        int(hit and on_x and on_y),
                    ),
                )


def observations(data, gene_trees):
    """Consume the physical index OG by OG and validate even unused trees."""
    binary = [(b, outgroup_order(b, data.branches)) for b in data.branches if b.left]
    with ZipFile(gene_trees) as archive:
        trees = inputs.tree_index(archive, data.ogs)
        for og in sorted(data.ogs):
            pairs = data.pairs.pop(og, {})
            if og not in trees:
                for sp in pairs:
                    data.coverage[sp]["missing_tree"] += 1
                continue
            tree = FamilyTree(archive.read(trees[og]).decode("utf-8-sig"), og, data.genes)
            observed = {}
            for sp, pair in pairs.items():
                if len(tree.tips.get(sp, ())) == 2:
                    data.coverage[sp]["observed_pairs"] += 1
                    observed[sp] = pair
                else:
                    data.coverage[sp]["missing_copy"] += 1
            if observed:
                yield from score_family(data, binary, og, observed, tree)
