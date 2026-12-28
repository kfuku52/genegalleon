"""Optional conditional test for one-edge displacement of ancestral WGD evidence."""

import argparse
import csv
import math
import re
from collections import Counter, defaultdict
from pathlib import Path


def _draws(n, marked, draws):
    """Number of subsets of size draws for each feasible marked count."""
    lo, hi = max(0, draws + marked - n), min(draws, marked)
    ways = math.comb(marked, lo) * math.comb(n - marked, draws - lo)
    yield lo, ways
    for k in range(lo, hi):
        ways = ways * (marked - k) * (draws - k) // ((k + 1) * (n - marked - draws + k + 1))
        yield k + 1, ways


def _shared_law(n, pl, pr, dl, dr):
    """Integer weights of PD + DP + DD conditional on P locations and D margins.

    PP is already removed. First assign left D among families without left P.
    Given DP = k, the available right D targets include pl + dl - k families
    hit on the left. This counts DD exactly once, even in mixed strata.
    """
    law = Counter()
    for dp, ways in _draws(n - pl, pr, dl):
        for other, count in _draws(n - pr, pl + dl - dp, dr):
            law[dp + other] += ways * count
    return law


def association_test(families):
    """Test a mapping OG -> (hashable stratum, left state, right state).

    States are 'P' (parent), 'D' (one edge below), or '-' (no match).
    Include eligible nonhits. The upper tail here is ungated.
    """
    result, _ = _association(families)
    return result


def _association(families):
    paths = Counter()
    strata = defaultdict(Counter)
    for stratum, left, right in families.values():
        if left not in ("P", "D", "-") or right not in ("P", "D", "-"):
            raise ValueError("Expected P, D or - on each daughter")
        path = left + right
        paths[path] += 1
        if path != "PP":
            strata[stratum][path] += 1

    observed = paths["PD"] + paths["DP"] + paths["DD"]
    # Saturating the right tail keeps the convolution small and avoids
    # subtracting two nearly equal probabilities for an enriched branch.
    total = {0: 1}
    expectations = []
    informative = set()
    for stratum, cells in strata.items():
        n = sum(cells.values())
        pl, pr = cells["P-"] + cells["PD"], cells["-P"] + cells["DP"]
        dl = cells["D-"] + cells["DP"] + cells["DD"]
        dr = cells["-D"] + cells["PD"] + cells["DD"]
        law = _shared_law(n, pl, pr, dl, dr)
        expectations.append(sum(k * w for k, w in law.items()) / sum(law.values()))
        if len(law) > 1:
            informative.add(stratum)
        if len(law) == 1 and 0 in law:
            continue
        updated = defaultdict(int)
        for old, ways in total.items():
            for new, count in law.items():
                updated[min(observed, old + new)] += ways * count
        total = updated

    p = max(math.ulp(0.), total[observed] / sum(total.values()))
    result = dict(eligible_families=len(families), informative_strata=len(informative),
                  left_p_families=paths["P-"] + paths["PD"] + paths["PP"],
                  right_p_families=paths["-P"] + paths["DP"] + paths["PP"],
                  left_d_families=paths["D-"] + paths["DP"] + paths["DD"],
                  right_d_families=paths["-D"] + paths["PD"] + paths["DD"],
                  pp_families=paths["PP"], pd_families=paths["PD"], dp_families=paths["DP"],
                  dd_families=paths["DD"], shared_families=observed, expected_shared=math.fsum(expectations),
                  association_p=p if families else None)
    return result, informative


def dispersion_test(families, left_components, right_components, direct_parent_p):
    """Require both cross-daughter association and direct parent enrichment.

    Each component map gives one connected region ID per child-hit OG.
    Count only D regions contributing to a shared path in a variable stratum.
    Supply the parent genome minimum Bonferroni-adjusted over all descendant
    tips, using one for each missing genome. The tests may be dependent.
    """
    if direct_parent_p is None or not 0 <= direct_parent_p <= 1:
        raise ValueError("direct_parent_p must be between zero and one")
    result, informative = _association(families)
    left = {left_components[og] for og, (s, a, b) in families.items() if s in informative and a == "D" and b != "-"}
    right = {right_components[og] for og, (s, a, b) in families.items() if s in informative and b == "D" and a != "-"}
    if not families:
        status = "no_eligible_families"
    elif not (result["pp_families"] or result["pd_families"] or result["dp_families"]):
        status = "ambiguous_dd" if result["dd_families"] else "no_parent_support"
    elif not result["shared_families"]:
        status = "no_displacement"
    elif not informative:
        status = "fixed_margins"
    elif min(len(left), len(right)) < 2:
        status = "limited_spread"
    else:
        status = "tested"
    dispersion_p = max(result["association_p"], direct_parent_p) if status == "tested" else None
    return dict(result, left_components=len(left), right_components=len(right), status=status,
                direct_parent_p=direct_parent_p, dispersion_p=dispersion_p)


def _by(values):
    """BY over the entire prespecified panel, substituting one for missing tests."""
    n = len(values)
    factor = n * math.fsum(1 / i for i in range(1, n + 1))
    order = sorted(range(n), key=lambda i: 1. if values[i] is None else values[i])
    adjusted = [None] * n
    bound = 1.
    for rank, i in reversed(list(enumerate(order, 1))):
        if values[i] is not None:
            bound = min(bound, values[i] * factor / rank)
            adjusted[i] = bound
    return adjusted


# Newick labels are literal, including underscores. Ignore internal labels,
# support and distances for matching, never use traversal order for branch IDs.
_TOKEN = re.compile(r"""\[[^\[\]]*\]|'(?:[^']|'')*'|"(?:[^"]|"")*"|[^\s()\[\],:;'"]+|\S""")


def _topology(path):
    tokens = iter(_TOKEN.findall(path.read_text(encoding="utf-8-sig")))
    token = next(tokens, None)
    rooting = set()
    children = {}
    tips = set()

    def advance():
        nonlocal token
        old = token
        token = next(tokens, None)
        return old

    def comments(at_root):
        while token and token.startswith("["):
            if not token.endswith("]"):
                raise ValueError("Unclosed Newick comment")
            note = advance()[1:-1].strip().lower()
            if not at_root:
                continue
            if note in ("&r", "&u"):
                rooting.add("yes" if note == "&r" else "no")
            rooting.update(re.findall(r"\bnwkit_rooted=([^:]+)", note))

    def label():
        if not token or token in "(),:;[]'\"":
            raise ValueError("Invalid Newick label")
        name = advance()
        if name[0] in "'\"":
            name = name[1:-1].replace(name[0] * 2, name[0])
        return name

    def subtree(at_root=False):
        comments(at_root)
        if token == "(":
            advance()
            groups = [subtree()]
            while token == ",":
                advance()
                groups.append(subtree())
            if len(groups) < 2 or advance() != ")":
                raise ValueError("Invalid Newick branching")
            comments(at_root)
            if token and token not in (":", ",", ")", ";"):
                label()
            clade = frozenset().union(*groups)
            children[clade] = tuple(sorted(groups, key=min))
        else:
            name = label()
            if not name or name in tips:
                raise ValueError(f"Empty or duplicate species tree tip: {name}")
            tips.add(name)
            clade = frozenset([name])
            children[clade] = ()
        comments(at_root)
        if token == ":":
            advance()
            comments(at_root)
            length = float(label())
            if not math.isfinite(length) or length < 0:
                raise ValueError("Invalid Newick branch length")
            comments(at_root)
        return clade

    root = subtree(at_root=True)
    if advance() != ";" or token or not children[root]:
        raise ValueError("Expected one Newick species tree ending in ';'")
    if rooting - {"yes"} or (not rooting and len(children[root]) != 2):
        raise ValueError("Expected a rooted species tree")
    return root, children


def _table(path, required, *, allowed=None):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", strict=True)
        header = reader.fieldnames or []
        fields = set(header)
        if (len(fields) != len(header) or "" in fields or not required <= fields
                or (allowed is not None and fields - allowed)):
            raise ValueError(f"Invalid or mismatched columns in {path}")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"Invalid row width in {path} at line {reader.line_num}")
            yield row


def _identifier(value):
    if not value or value.strip() != value or any(c in value for c in "\r\n\t"):
        raise ValueError(f"Invalid identifier: {value!r}")
    return value


def _count(value):
    if value in {"NA", "nan", "", "."}:
        return None
    number = float(value)
    if not number.is_integer() or number < 0:
        raise ValueError(f"Invalid gene count: {value}")
    return int(number)


def _counts(path, tips):
    result = {}
    for row in _table(path, tips, allowed=tips | {"Orthogroup", "family_id", "Total"}):
        if ("family_id" in row) == ("Orthogroup" in row):
            raise ValueError("Expected one family ID column in counts")
        family = _identifier(row.get("family_id", row.get("Orthogroup")))
        if family in result:
            raise ValueError(f"Duplicate count family: {family}")
        values = {sp: _count(row[sp]) for sp in tips}
        total = _count(row.get("Total", ""))
        observed = sum(x for x in values.values() if x is not None)
        if total is not None and (total < observed or (None not in values.values() and total != observed)):
            raise ValueError(f"Inconsistent Total for {family}")
        result[family] = values
    if not result:
        raise ValueError("Empty gene-count table")
    return result


def _probability(value):
    if value == "NA":
        return None
    p = float(value)
    if not 0 <= p <= 1:
        raise ValueError(f"Invalid probability: {value}")
    return p


_IDS = {"species_event_id", "branch_id"}


def _hierarchy(path, clades):
    records, ids, events = {}, set(), set()
    for row in _table(path, _IDS | {"descendant_taxa", "status", "p", "q"}):
        names = next(csv.reader([row["descendant_taxa"]], strict=True))
        clade = frozenset(names)
        event = _identifier(row["species_event_id"])
        branch = row["branch_id"]
        if (clade not in clades or len(names) != len(clade) or clade in records
                or event in events or branch in ids or not re.fullmatch("0|[1-9][0-9]*", branch)):
            raise ValueError(f"Mismatched or duplicate hierarchy branch: {row['descendant_taxa']}")
        ids.add(branch)
        events.add(event)
        p, q = _probability(row["p"]), _probability(row["q"])
        if (p is None) != (q is None) or (row["status"] == "tested") != (p is not None):
            raise ValueError(f"Inconsistent hierarchy status and probabilities for {event}")
        records[clade] = dict(species_event_id=event, branch_id=branch, descendant_taxa=row["descendant_taxa"],
                              baseline_status=row["status"], baseline_p=p, baseline_q=q)
    if records.keys() != clades:
        raise ValueError("Hierarchy must cover every nonroot species-tree branch")
    return records


def _components(blocks):
    """Connect blocks on this branch through ANY shared family, across genomes too."""
    parents = {}

    def root(og):
        while parents[og] != og:
            parents[og] = parents[parents[og]]
            og = parents[og]
        return og

    for families in blocks.values():
        first = next(iter(families))
        parents.setdefault(first, first)
        representative = root(first)
        for family in families:
            parents.setdefault(family, family)
            parents[root(family)] = representative
    return {family: root(family) for family in parents}


def _evidence(directory, records, counts, children):
    lookup = {(r["species_event_id"], r["branch_id"]): clade for clade, r in records.items()}

    def identify(row):
        clade = lookup.get((row["species_event_id"], row["branch_id"]))
        if not clade or row["species"] not in clade:
            raise ValueError(f"Unknown or mismatched branch, event or species: {row['species_event_id']}")
        return clade, row["species"]

    genomes = {c: {} for c in records}
    for row in _table(directory / "hierarchy_genomes.tsv", _IDS | {"species", "p"}):
        clade, sp = identify(row)
        if sp in genomes[clade]:
            raise ValueError(f"Duplicate genome for {row['species_event_id']} in {sp}")
        p = _probability(row["p"])
        if p is None:
            raise ValueError(f"Missing genome probability for {row['species_event_id']} in {sp}")
        genomes[clade][sp] = p
    # Missing tips contribute p=1 and still count in the Bonferroni factor.
    direct = {c: min(1., len(c) * min(ps.values(), default=1.)) for c, ps in genomes.items()}

    matched = {c: defaultdict(set) for c in records}
    replicated = defaultdict(set)
    owners = {}
    fields = _IDS | {"family_id", "species", "replicated_node"}
    for row in _table(directory / "self_tree_pairs.tsv", fields):
        clade, sp = identify(row)
        og = row["family_id"]
        if og not in counts or row["replicated_node"] not in ("0", "1"):
            raise ValueError(f"Unknown pair family or invalid replication flag: {og}")
        if counts[og][sp] is not None and counts[og][sp] < 2:
            raise ValueError(f"Pair inconsistent with copy count for {og} in {sp}")
        if "gene_a" in row or "gene_b" in row:
            genes = {_identifier(row.get(key)) for key in ("gene_a", "gene_b")}
            if len(genes) != 2 or any(owners.setdefault((sp, gene), og) != og for gene in genes):
                raise ValueError(f"Invalid pair or conflicting gene family for {og} in {sp}")
        matched[clade][og].add(sp)
        if row["replicated_node"] == "1":
            replicated[clade, og].add(sp)

    blocks = {c: {} for c in records}
    supported = defaultdict(set)
    fields = _IDS | {"species", "block_id", "family_ids"}
    for row in _table(directory / "self_tree_blocks.tsv", fields):
        clade, sp = identify(row)
        key = sp, _identifier(row["block_id"])
        families = frozenset(row["family_ids"].split(","))
        if (blocks[clade].setdefault(key, families) != families
                or ("supporting_families" in row and int(row["supporting_families"]) != len(families))):
            raise ValueError(f"Inconsistent block membership: {key}")
        for og in families:
            supported[clade, og].add(sp)

    if replicated != supported:
        raise ValueError("Replicated pairs and block memberships disagree")
    for (clade, og), species in replicated.items():
        if any(group.isdisjoint(species) for group in children[clade]):
            raise ValueError(f"Incomplete replicated evidence for {og}")
    return matched, {clade: _components(data) for clade, data in blocks.items()}, direct


def _branch(clade, sister, children, counts, matched, components, direct_parent_p):
    groups = children[clade]
    if len(groups) != 2:
        empty = dispersion_test({}, {}, {}, direct_parent_p)
        return dict(empty, status="nonbinary" if groups else "tip", ambiguous_pp_families=0)

    left, right = groups
    # Preserve each grandchild's copy profile: a replicated D requires an
    # anchor in every one of those groups. A tip has just its own profile.
    subgroups = [group for side in groups for group in (children[side] or (side,))]
    required = clade | sister
    families = {}
    ambiguous = 0
    for og, copies in counts.items():
        if any(copies[sp] is None for sp in required):
            continue
        outgroup = sum(copies[sp] > 0 for sp in sister)
        if not outgroup or not all(any(copies[sp] >= 2 for sp in side) for side in groups):
            continue
        parent = matched[clade].get(og, set())
        if parent & left and parent & right and og not in components[clade]:
            # These P matches belong to different unreplicated splits.
            ambiguous += 1
            continue
        profile = tuple(tuple(sorted(copies[sp] for sp in group)) for group in subgroups)
        states = ["P" if parent & side else "D" if og in components[side] else "-" for side in groups]
        families[og] = ((profile, outgroup), *states)
    result = dispersion_test(families, components[left], components[right], direct_parent_p)
    return dict(result, ambiguous_pp_families=ambiguous)


def evaluate(tree, evidence, counts, alpha=0.05):
    """Validate the complete panel before producing any output."""
    if not 0 < alpha < 1:
        raise ValueError("alpha must be between zero and one")
    root, children = _topology(tree)
    sisters = {c: parent - c for parent, groups in children.items() for c in groups}
    records = _hierarchy(evidence / "hierarchy_branches.tsv", set(sisters))
    copies = _counts(counts, root)
    matched, components, direct = _evidence(evidence, records, copies, children)
    rows = []
    for clade, record in records.items():
        result = _branch(clade, sisters[clade], children, copies, matched, components, direct[clade])
        groups = children[clade]
        daughter_ids = [records[group]["branch_id"] for group in groups] if len(groups) == 2 else [None, None]
        tests = [p for p in (record["baseline_p"], result["dispersion_p"]) if p is not None]
        factor = 2 if groups else 1
        combined = min(1., factor * min(tests)) if tests else None
        rows.append(dict(record, left_branch_id=daughter_ids[0], right_branch_id=daughter_ids[1],
                         **result, combined_p=combined))
    rows.sort(key=lambda row: int(row["branch_id"]))
    adjusted = _by([row["combined_p"] for row in rows])
    for i, row in enumerate(rows):
        q = adjusted[i]
        row.update(combined_q=q, assessment="unassessed" if q is None else
                   "supported" if q <= alpha else "not_significant")
    return rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tree", type=Path, required=True, help="Rooted species Newick")
    parser.add_argument("--evidence", type=Path, required=True,
                        help="Directory with hierarchy_branches.tsv, hierarchy_genomes.tsv, "
                             "self_tree_pairs.tsv and self_tree_blocks.tsv")
    parser.add_argument("--counts", type=Path, required=True, help="Matching full orthogroup gene counts TSV")
    parser.add_argument("--out", type=Path, required=True, help="New branch results TSV (must not exist)")
    parser.add_argument("--alpha", type=float, default=0.05, help="Combined BY assessment level (default 0.05)")
    args = parser.parse_args(argv)
    try:
        rows = evaluate(args.tree, args.evidence, args.counts, args.alpha)
        with args.out.open("x", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
            writer.writeheader()
            for row in rows:
                writer.writerow({k: "NA" if v is None else v for k, v in row.items()})
    except (OSError, ValueError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
