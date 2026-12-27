"""Readers for a membership panel, its clades, physical self links and tree ZIP."""

from collections import Counter, defaultdict
from contextlib import contextmanager
from dataclasses import dataclass, field
from pathlib import Path, PurePosixPath, PureWindowsPath
from tempfile import TemporaryDirectory
from typing import NamedTuple


def identifier(value):
    if value in {"", ".", ".."} or not value.isprintable() or any(c in value for c in ' ,/\\"'):
        raise ValueError(f"invalid identifier {value!r}")
    return value


def names(cell):
    return [identifier(part.strip(" ")) for part in cell.split(",")]


def table(path):
    with path.open(encoding="utf-8-sig") as stream:
        header = stream.readline().rstrip("\n").split("\t")
        if "" in header or len(set(header)) != len(header):
            raise ValueError(f"{path}: empty or duplicate column")
        yield header
        for i, line in enumerate(stream, 2):
            row = line.rstrip("\n").split("\t")
            if len(row) != len(header):
                raise ValueError(f"{path}:{i}: wrong column count")
            yield row


def membership(path):
    rows = table(path)
    label, *columns = next(rows)
    if label != "Orthogroup" or not columns:
        raise ValueError("expected Orthogroup and species columns")
    species = frozenset(identifier(s) for s in columns)
    families, genes = {}, {}
    for og, *cells in rows:
        if identifier(og) in families:
            raise ValueError(f"duplicate OG {og}")
        copies = {}
        for sp, cell in zip(columns, cells, strict=True):
            if cell:
                members = names(cell)
                copies[sp] = len(members)
                owner = og, sp
                for gene in members:
                    if gene in genes:
                        raise ValueError(f"duplicate or ambiguous gene {gene}")
                    genes[gene] = owner
        if not copies:
            raise ValueError(f"empty OG {og}")
        families[og] = copies
    if not families:
        raise ValueError("empty membership")
    return species, families, genes


class Branch(NamedTuple):
    branch_id: str
    taxa: frozenset
    parent_id: str
    left: frozenset
    right: frozenset
    sister: frozenset
    outside: frozenset

    @property
    def status(self):
        if len(self.taxa) == 1:
            return "tip"
        if not self.left:
            return "unresolved_daughters"
        return "binary" if self.sister else "unresolved_parent"


def read_branches(path, species):
    rows = table(path)
    header = next(rows)
    bid, taxa = (header.index(key) for key in ("branch_id", "descendant_taxa"))
    branches = {}
    for row in rows:
        branch = identifier(row[bid])
        items = names(row[taxa])
        group = frozenset(items)
        if branch in branches or len(items) != len(group) or not group <= species:
            raise ValueError(f"{branch}: duplicate branch or duplicate/unknown taxon")
        for other in branches.values():
            if group == other or (group & other and not (group < other or other < group)):
                raise ValueError(f"{branch}: repeated or crossing clade")
        branches[branch] = group
    if {next(iter(g)) for g in branches.values() if len(g) == 1} != species:
        raise ValueError("hierarchy must have one tip per membership species")

    # With complete tips and nested/disjoint clades, immediate children partition
    # their parent. A full-set row and the implicit root induce the same partition.
    ids = {group: key for key, group in branches.items()}
    parent, children = {}, defaultdict(list)
    for group in ids:
        if group != species:
            above = min((g for g in ids if group < g), key=len, default=species)
            parent[group] = above
            children[above].append(group)
    result = []
    empty = frozenset()
    for key, group in sorted(branches.items()):
        if group == species:
            continue
        above = parent[group]
        left = right = empty
        if len(children[group]) == 2:
            left, right = sorted(children[group], key=min)
        sister = above - group if len(children[above]) == 2 else empty
        result.append(Branch(key, group, ids.get(above, ""), left, right, sister, species - above))
    if not result:
        raise ValueError("no non-root branches")
    return result


class Span(NamedTuple):
    chrom: str
    start: int
    end: int


class Link(NamedTuple):
    genes: tuple[str, str]
    chroms: tuple[str, str]
    copies: int


def check_species(gene, sp, genes):
    if identifier(gene) in genes and genes[gene][1] != sp:
        raise ValueError(f"{gene} does not belong to {sp}")


def positions(path, sp, genes):
    bed, chroms = {}, {}
    with path.open(encoding="utf-8-sig") as stream:
        for i, line in enumerate(stream, 1):
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 4 or not all(x.isascii() and x.isdecimal() for x in fields[1:3]):
                raise ValueError(f"{path}:{i}: invalid BED columns")
            chrom, start, end, gene = fields[:4]
            check_species(gene, sp, genes)
            span = Span(chroms.setdefault(identifier(chrom), chrom), int(start), int(end))
            if span.start >= span.end or gene in bed:
                raise ValueError(f"{path}:{i}: invalid or repeated BED locus {gene}")
            bed[gene] = span
    if not bed:
        raise ValueError(f"{path}: empty BED")
    return bed


def blocks(path, sp, genes, bed):
    links = None
    found = False
    with path.open(encoding="utf-8-sig") as stream:
        for i, line in enumerate(stream, 1):
            line = line.strip()
            if line == "###":
                if links:
                    yield links
                links = set()
            elif line and not line.startswith("#"):
                fields = line.split()
                if links is None or len(fields) != 3:
                    raise ValueError(f"{path}:{i}: expected ### then three-column anchors")
                for gene in fields[:2]:
                    check_species(gene, sp, genes)
                    if bed is not None and gene not in bed:
                        raise ValueError(f"{path}:{i}: anchor absent from BED: {gene}")
                links.add(tuple(fields[:2]))
                found = True
    if links:
        yield links
    if not found:
        raise ValueError(f"{path}: empty anchors")


def valid_arms(links, bed):
    arms = []
    for side in (0, 1):
        loci = [bed[pair[side]] for pair in links]
        chrom = loci[0].chrom
        if any(p.chrom != chrom for p in loci):
            return False
        arms.append(Span(chrom, min(p.start for p in loci), max(p.end for p in loci)))
    left, right = sorted(arms)
    return left.chrom != right.chrom or left.end <= right.start


@dataclass
class Panel:
    branches: list
    ogs: set
    genes: dict
    links: dict = field(default_factory=lambda: defaultdict(dict))
    missing_beds: list = field(default_factory=list)
    missing_anchors: list = field(default_factory=list)
    invalid_arms: Counter = field(default_factory=Counter)
    ambiguous_pairs: Counter = field(default_factory=Counter)
    empty_anchors: list = field(default_factory=list)


def collect_links(data, sp, families, bed_path, anchors):
    # Keep only one BED in memory. A missing placement file cannot certify arms,
    # but any supplied links still have to pass syntax and species checks.
    bed = positions(bed_path, sp, data.genes) if bed_path else None
    if bed is None:
        data.missing_beds.append(sp)
    if not anchors:
        data.missing_anchors.append(sp)
        return
    if anchors.stat().st_size == 0:
        data.empty_anchors.append(sp)
        return
    hits = defaultdict(set)
    for links in blocks(anchors, sp, data.genes, bed):
        if bed is None:
            continue
        if not valid_arms(links, bed):
            data.invalid_arms[sp] += 1
            continue
        for x, y in links:
            if x in data.genes and data.genes[x] == data.genes.get(y):
                pair = (x, y) if bed[x] < bed[y] else (y, x)
                hits[data.genes[x][0]].add(pair)
    for og, options in hits.items():
        if len(options) != 1:
            data.ambiguous_pairs[sp] += 1
            continue
        (pair,) = options
        chroms = bed[pair[0]].chrom, bed[pair[1]].chrom
        data.links[og][sp] = Link(pair, chroms, families[og][sp])


def species_files(folder, suffix, species):
    if not folder.is_dir():
        raise ValueError(f"missing directory {folder}")
    paths = {}
    for path in folder.glob(f"*{suffix}"):
        sp = path.name.removesuffix(suffix)
        if sp not in species or not path.is_file():
            raise ValueError(f"unknown species or invalid file {path}")
        paths[sp] = path
    return paths


def read_panel(panel, anchors):
    species, families, genes = membership(panel / "MCL_Orthogroups.tsv")
    branches = read_branches(panel / "hierarchy_branches.tsv", species)
    beds = species_files(panel / "bed", ".bed", species)
    raw = species_files(anchors, ".anchors", species)
    if any(anchors.glob("*.anchors.gz")):
        raise ValueError("expected uncompressed self anchors")
    if not raw:
        raise ValueError("no self anchor files")
    data = Panel(branches, set(families), genes)
    for sp in sorted(species):
        collect_links(data, sp, families, beds.get(sp), raw.get(sp))
    if len(data.empty_anchors) == len(raw):
        raise ValueError("all self anchor files are empty")
    return data


def tree_index(archive, families):
    trees = {}
    for entry in archive.infolist():
        path = PurePosixPath(entry.filename)
        if entry.orig_filename != entry.filename:
            raise ValueError(f"ambiguous ZIP path {entry.orig_filename!r}")
        if entry.is_dir() or not path.name.endswith("_root.nwk"):
            continue
        if path.is_absolute() or PureWindowsPath(path).is_absolute() or ".." in path.parts or "\\" in entry.filename:
            raise ValueError(f"invalid tree path {entry.filename}")
        og = path.name.removesuffix("_root.nwk")
        if og in trees or og not in families:
            raise ValueError(f"duplicate or unknown tree family {og}")
        if not entry.file_size:
            raise ValueError(f"empty tree for {og}")
        trees[og] = entry
    if not trees:
        raise ValueError("no *_root.nwk trees in archive")
    return trees


@contextmanager
def new_output(out):
    """Stream to private files, then create NEW exclusively after validation."""
    if out.exists() or out.is_symlink():
        raise FileExistsError(f"output already exists: {out}")
    parent = next(p for p in out.parents if p.is_dir())
    with TemporaryDirectory(dir=parent) as temp:
        stage = Path(temp)
        yield stage
        out.mkdir(parents=True)
        for path in stage.iterdir():
            (out / path.name).hardlink_to(path)
