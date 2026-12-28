"""Root-independent edge queries on a single gene family."""

import math
import re
from collections import defaultdict
from typing import NamedTuple

NEWICK_FIELD = re.compile(r"\s+|\[[^\[\]]*\]|'(?:[^']|'')*'|[(),:;]|[^\s(),:;'\[\]]+")
BRANCH_LENGTH = re.compile(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?")


class FamilyTree:
    """One bit per edge. Each tip stores the edges from the serialization root.

    XOR of two such paths is exactly the set of edges separating the two
    genes. All queries below use equality or inequality across a single edge
    at a time, so complementing any bipartition cannot change the answer.
    """

    def __init__(self, text, og, genes):
        self.paths = {}
        self.tips = defaultdict(list)
        stack = []
        path, edge = 0, 1
        state, end = "start", 0
        for match in NEWICK_FIELD.finditer(text):
            field = match.group()
            if match.start() != end:
                raise ValueError(f"{og}: malformed Newick at {end}")
            end = match.end()
            if field.isspace():
                continue
            if state == "done":
                raise ValueError(f"{og}: extra text or multiple trees")
            if field.startswith("["):
                continue
            if field == "(" and state == "start":
                stack.append(path)
                path |= edge
                edge <<= 1
            elif field in {",", ")", ";"} and state in {"label", "group", "length"}:
                if field == ";" and not stack:
                    state = "done"
                    continue
                if not stack or field == ";":
                    raise ValueError(f"{og}: unbalanced Newick")
                if field == ",":
                    path = stack[-1] | edge
                    edge <<= 1
                    state = "start"
                else:
                    path = stack.pop()
                    state = "group"
            elif field == ":" and state in {"label", "group"}:
                state = "number"
            elif state == "number" and BRANCH_LENGTH.fullmatch(field) and math.isfinite(float(field)):
                state = "length"
            elif field not in {"(", ",", ")", ";", ":"} and state in {"start", "group"}:
                if state == "start":
                    gene = field[1:-1].replace("''", "'") if field.startswith("'") else field
                    if gene in self.paths or gene not in genes or genes[gene][0] != og:
                        raise ValueError(f"{og}: duplicate or mismatched leaf {gene}")
                    self.paths[gene] = path
                    self.tips[genes[gene][1]].append(gene)
                state = "label"
            else:
                raise ValueError(f"{og}: unexpected Newick token {field!r}")
        if end != len(text) or state != "done":
            raise ValueError(f"{og}: incomplete Newick")
        for tips in self.tips.values():
            tips.sort()


def two_by_two(x, y, z, w):
    """All edges separating x,y from z,w. Each argument is a tip path."""
    return (x ^ z) & ~((x ^ y) | (z ^ w))


class Observation(NamedTuple):
    topology: str
    state: str
    b_with_a1: str = ""
    pair1_split: int | str = ""
    pair2_split: int | str = ""
    quartet_split: int | str = ""
    witness_species: str = ""
    witness_gene1: str = ""
    witness_gene2: str = ""
    witness_anchored: int = 0


class Projection:
    """Share the sampled S and O constraints across an OG's focal quartets."""

    def __init__(self, tree, branch, links):
        self.tree = tree
        self.parent_resolved = bool(branch.sister)
        tips = tree.tips if tree else {}
        self.sister = sorted(branch.sister.intersection(tips))
        self.outside = sorted(branch.outside.intersection(tips))
        self.witnesses = []
        # For a gene x, (path[x] ^ reference) & fixed contains exactly the
        # edges separating x from every external gene. Never include other
        # focal genes in this constraint, even paralogs of the sampled tips.
        self.reference = self.fixed = 0
        if self.sister or self.outside:
            paths = tree.paths
            external = (paths[g] for sp in self.sister + self.outside for g in tips[sp])
            self.reference = next(external)
            variable = 0
            for path in external:
                variable |= path ^ self.reference
            self.fixed = ~variable

            # Direct witnesses take precedence. For sequence-only witnesses,
            # a split of a species must separate its first gene from some other
            # gene. This linear list suffices even for many retained copies.
            other = []
            for sp in self.sister:
                genes = tips[sp]
                if sp in links:
                    x, y = links[sp].genes
                    if x in paths and y in paths:
                        self.witnesses.append((paths[x] ^ paths[y], sp, x, y, 1))
                x = genes[0]
                for y in genes[1:]:
                    other.append((paths[x] ^ paths[y], sp, x, y, 0))
            self.witnesses.extend(other)

    def score(self, a, b):
        if self.tree is None:
            return Observation("untested", "missing_tree")
        paths = self.tree.paths
        try:
            a1, a2 = paths[a.genes[0]], paths[a.genes[1]]
            b1, b2 = paths[b.genes[0]], paths[b.genes[1]]
        except KeyError:
            return Observation("untested", "missing_copy")

        cross = two_by_two(a1, b1, a2, b2)
        partner = b.genes[0]
        if not cross:
            cross = two_by_two(a1, b2, a2, b1)
            partner = b.genes[1]
        if not cross:
            state = "same_species" if two_by_two(a1, a2, b1, b2) else "unresolved"
            return Observation(state, state)
        if not self.parent_resolved:
            return Observation("cross", "unresolved_parent", partner)
        if not self.sister and not self.outside:
            # With only Q retained, the two pair splits coincide. There is
            # no edge with four genes opposite a nonempty external set.
            return Observation("cross", "missing_sister", partner, 1, 1, 0)

        ref = self.reference
        fixed_cross = cross & self.fixed
        first = bool(fixed_cross & (a1 ^ ref))
        second = bool(fixed_cross & (a2 ^ ref))
        whole = bool(self.fixed & (a1 ^ ref) & (a2 ^ ref) & (b1 ^ ref) & (b2 ^ ref))
        splits = partner, int(first), int(second), int(whole)
        for separating, sp, x, y, linked in self.witnesses:
            shared = cross & separating
            if shared:
                # Orient the physical witness with respect to a1, never the
                # Newick root. Any qualifying edge gives the same orientation.
                if shared & (a1 ^ paths[x]):
                    x, y = y, x
                return Observation("cross", "inherited", *splits, sp, x, y, linked)
        if not self.sister:
            state = "missing_sister"
        elif not self.outside:
            state = "no_outgroup"
        elif first and second and whole:
            state = "focal"
        else:
            state = "ambiguous"
        return Observation("cross", state, *splits)
