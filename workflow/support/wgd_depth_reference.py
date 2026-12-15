"""Select directional depth comparisons without using copy-depth estimates."""

from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from contextlib import nullcontext
from heapq import nlargest
from itertools import batched, starmap
from multiprocessing import get_context
from pathlib import Path

try:
    from parallel_io import ordered_bounded_results
    from wgd_cross_synteny import WINDOW_GENES, coordinates
    from wgd_depth import DepthScan, observe_links, tag_families, tracks
except ImportError:
    from .parallel_io import ordered_bounded_results
    from .wgd_cross_synteny import WINDOW_GENES, coordinates
    from .wgd_depth import DepthScan, observe_links, tag_families, tracks

QUALITY_FIELDS = ("species", "loci", "placed", "window_contigs", "windows", "window_loci",
                  "conserved_ogs", "covered_ogs", "quality", "risk")
PLAN_FIELDS = ("species_event_id", "branch_id", "role", "species", "daughter", "split",
               "events", "sensitive", "distance", "quality", "rank", "reason")


def read_sources(rows, names, resolve, hashes, digest):
    fields = {"species", "bed", "protein"}
    if not rows or not fields <= rows[0].keys() or rows[0].keys() - fields - {"alignment_bed", "risk"}:
        raise ValueError("Depth genomes require species, bed, protein and optional alignment_bed, risk")
    sources = {}
    for row in rows:
        sp = row["species"]
        if sp not in names or sp in sources:
            raise ValueError(f"Expected a unique self-synteny species for depth: {sp}")
        if row.get("risk", "0") not in ("0", "1"):
            raise ValueError(f"Depth genome risk must be 0 or 1: {sp}")
        source = {"risk": int(row.get("risk", 0))}
        for key in ("bed", "protein", "alignment_bed"):
            if key == "alignment_bed" and not row.get(key):
                continue
            if not row[key]:
                raise ValueError(f"Missing depth {key} for {sp}")
            path = resolve(row[key], "")
            source[key] = str(path)
            if str(path) not in hashes:
                hashes[str(path)] = digest(path)
        sources[sp] = source
    return sources


def _check_genome(sp, source):
    from Bio.SeqIO.FastaIO import SimpleFastaParser

    full = source.get("alignment_bed", source["bed"])
    intervals = {}
    bed = coordinates(full, sp, intervals=intervals)
    remaining = set(bed)
    with open(source["protein"], encoding="utf-8") as handle:
        for title, sequence in SimpleFastaParser(handle):
            gene = title.split(maxsplit=1)[0] if title.strip() else ""
            if not sequence or gene not in remaining:
                raise ValueError(f"Unexpected or duplicate depth protein for {sp}: {gene}")
            remaining.remove(gene)
    if remaining:
        raise ValueError(f"Missing depth proteins for {sp}: {len(remaining)}")
    if full == source["bed"]:
        return bed, len(bed)
    selected = {}
    subset = coordinates(source["bed"], sp, intervals=selected)
    contigs = {c for c, _ in subset.values()}
    if (any(bed.get(g) != pos or selected[g] != intervals[g] for g, pos in subset.items())
            or sum(c in contigs for c, _ in bed.values()) != len(subset)):
        raise ValueError(f"Depth BED must retain whole contigs from the alignment BED for {sp}")
    return subset, len(bed)


def _quality_row(sp, source, cells, markers, family_ids):
    bed, loci = _check_genome(sp, source)
    if not any(g.strip() in bed for cell in cells if cell for g in cell.split(",")):
        raise ValueError(f"No depth BED genes in the family membership for {sp}")
    sizes = Counter(c for c, _ in bed.values())
    windows = sum(n // WINDOW_GENES for n in sizes.values())
    usable = sum(n for n in sizes.values() if n >= WINDOW_GENES)
    covered = sum(any(g.strip() in bed for g in cells[i].split(",")) for i in markers)
    quality = usable / loci * (covered / len(markers) if markers else 1)
    row = dict(species=sp, loci=loci, placed=len(bed), window_contigs=sum(n >= WINDOW_GENES for n in sizes.values()),
               windows=windows, window_loci=usable, conserved_ogs=len(markers), covered_ogs=covered,
               quality=quality, risk=source.get("risk", 0))
    return row, tag_families(bed, cells, family_ids) if family_ids is not None else None


def _map(pool, function, args, workers):
    if pool is None:
        yield from starmap(function, args)
    else:
        yield from ordered_bounded_results(pool, function, args, max_pending=2 * workers)


def genome_quality(sources, members, *, beds=None, family_key=None, pool=None, workers=1):
    """Validate each proteome once. Only send each worker its own membership column."""
    names = sorted(sources)
    markers = [i for i, r in enumerate(members)
               if sum(bool(r[s].strip()) and "," not in r[s] for s in names) * 2 > len(names)]
    family_ids = tuple(r[family_key] for r in members) if beds is not None else None
    args = ((s, sources[s], [r[s] for r in members], markers, family_ids) for s in names)
    rows = {}
    for row, bed in _map(pool, _quality_row, args, workers):
        sp = row["species"]
        rows[sp] = row
        if beds is not None:
            beds[sp] = bed
    return rows


def select(tree, primary, quality):
    """Return one target per daughter and two references plus a pre-ranked reserve."""
    from nwkit.clade_index import CladeIndex, LcaIndex
    from nwkit.util import assign_branch_ids

    index, lcas = CladeIndex(tree), LcaIndex(tree)
    ids = assign_branch_ids(tree)
    by_clade = {r["species_event_id"]: r for r in primary}
    calls = {}
    tips = {}
    for node in tree.descendants("preorder"):
        row = by_clade[index.clade_id_for_node(node)]
        calls[node] = row.get("age_assessment", row.get("assessment"))
        if node.is_leaf:
            tips[node.name] = node
    audit, panels = [], {}
    for event in sorted((n for n in calls if calls[n] == "supported"), key=ids.get):
        groups, candidates = defaultdict(list), []
        event_id = index.clade_id_for_node(event)
        for sp, tip in sorted(tips.items()):
            entry = quality.get(sp)
            score = entry["quality"] if entry else 0
            split = lcas.common_ancestor(event, tip)
            target = split is event
            node = tip
            distance, events, sensitive = 0., 0, int(bool(entry and entry["risk"]))
            daughter = event
            while node is not split:
                events += int(calls[node] == "supported")
                sensitive += int(calls[node] in ("age_sensitive", "tree_dominated"))
                distance += node.dist
                daughter = node
                node = node.up
            row = dict(species_event_id=event_id, branch_id=ids[event],
                       role="target" if target else "reference", species=sp,
                       daughter=ids[daughter] if target else "NA",
                       split="NA" if target else ids.get(split, "root"), events=events,
                       sensitive=sensitive, distance=distance, quality=score, rank="NA", reason="lower_rank")
            audit.append(row)
            if not entry:
                row["reason"] = "no_genome"
            elif target:
                if events:
                    row["reason"] = "later_event"
                else:
                    groups[ids[daughter]].append(row)
            elif entry["window_contigs"] < 2:
                row["reason"] = "too_few_contigs"
            else:
                node = event.up
                while node is not split and calls[node] != "supported":
                    node = node.up
                if node is split:
                    candidates.append(row)
                else:
                    row["reason"] = "earlier_event"
        targets, refs = [], []
        for _, group in sorted(groups.items()):
            chosen = min(group, key=lambda r: (r["sensitive"], -r["quality"], r["distance"], r["species"]))
            chosen.update(rank=1, reason="daughter_representative" if not event.is_leaf else "focal_tip")
            targets.append(chosen["species"])
        seen = set()
        while candidates and len(refs) < 3 and targets:
            # A clean path takes priority. Within a tier, diversify split nodes before reusing one.
            chosen = min(candidates, key=lambda r: (r["events"] + r["sensitive"], r["split"] in seen,
                         r["distance"] / r["quality"] if r["quality"] else float("inf"), -r["quality"], r["species"]))
            candidates.remove(chosen)
            refs.append(chosen["species"])
            chosen.update(rank=len(refs), reason="reserve" if len(refs) == 3 else
                          "same_split" if chosen["split"] in seen else "new_split")
            seen.add(chosen["split"])
        panels[ids[event]] = refs, targets
    return panels, audit


def compute_pair(sources, ref, target, directory, cpus):
    """Run unquotaed JCVI on whole proteomes, then retain only the requested contigs."""
    import shutil
    import subprocess
    import sys
    import tempfile

    directory.mkdir(parents=True)
    with tempfile.TemporaryDirectory(dir=directory) as scratch:
        work = Path(scratch)
        for sp, prefix in ((ref, "target"), (target, "query")):
            src = sources[sp]
            shutil.copyfile(src.get("alignment_bed") or src["bed"], work / (prefix + ".bed"))
            shutil.copyfile(src["protein"], work / (prefix + ".pep"))
        with (directory / "comparison.log").open("w") as log:
            def run(*args):
                subprocess.run(args, cwd=work, stdout=log, stderr=subprocess.STDOUT, check=True)

            # Check the aligner return code directly before JCVI can consume a partial file.
            run("diamond", "makedb", "--in", "query.pep", "--db", "query.pep", "-p", str(cpus))
            run("diamond", "blastp", "--threads", str(cpus), "--query", "target.pep", "--db", "query.pep",
                "--out", "target.query.last", "--ultra-sensitive", "--max-target-seqs", "1000",
                "--evalue", "1e-5", "--outfmt", "6")
            if (work / "target.query.last").stat().st_size:
                run(sys.executable, "-m", "jcvi.compara.catalog", "ortholog", "target", "query", "--dbtype=prot",
                    "--align_soft=diamond_blastp", "--no_strip_names", "--no_dotplot", f"--cpus={cpus}",
                    "--cscore=0.7", "--min_size=4", "--dist=20", "--ignore_zero_anchor")
            else:
                (work / "target.query.anchors").touch()
        a, b = (coordinates(sources[sp]["bed"], sp) for sp in (ref, target))
        with (work / "target.query.anchors").open() as raw, (work / "selected").open("w") as out:
            for line in raw:
                if line.startswith("#"):
                    out.write(line)
                elif line.strip():
                    x, y = line.split()[:2]
                    if x in a and y in b:
                        out.write(line)
        result = directory / "direct.anchors"
        (work / "selected").rename(result)
        return result


COMPARISON_FIELDS = ("branch_id", "reference", "target", "round", "reason", "source", "anchors", "sha256")


def compute_missing(sources, paths, cpus):
    """Share one CPU budget among independent DIAMOND/JCVI jobs in private directories."""
    if not paths:
        return {}
    # Keep at least eight threads per large search when splitting, at most four live databases.
    jobs = min(len(paths), max(1, cpus // 8), 4)
    if jobs == 1:
        return {pair: compute_pair(sources, *pair, path, cpus) for pair, path in paths.items()}

    # A worker keeps its thread allowance even if comparisons finish out of order.
    from queue import SimpleQueue

    slots = SimpleQueue()
    for i in range(jobs):
        slots.put(cpus // jobs + int(i < cpus % jobs))

    def align(pair, path):
        threads = slots.get()
        try:
            return compute_pair(sources, *pair, path, threads)
        finally:
            slots.put(threads)

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        return dict(zip(paths, _map(pool, align, paths.items(), jobs), strict=True))


def tool_identity():
    import importlib.metadata
    import subprocess

    return {"jcvi": importlib.metadata.version("jcvi"),
            "diamond": subprocess.check_output(["diamond", "version"], text=True).strip()}


def _observe_batch(batch):
    from nwkit.util import read_tree

    tested, support = set(), set()
    for raw, membership, requests in batch:
        tree = read_tree(raw.decode("utf-8"), "auto", True, rooted="auto", quiet=True)
        observe_links(requests, tree, membership, tested, support)
    return tested, support


def _observe_requests(scan, path, family_members, pool, workers):
    """Read each requested member once in archive order, then parse and test in bounded batches."""
    from zipfile import ZipFile

    if not scan.requests:
        return
    with ZipFile(path) as archive:
        def items():
            for member in archive.infolist():
                name = member.filename.rsplit("/", 1)[-1]
                if member.is_dir() or not name.endswith("_root.nwk"):
                    continue
                family = name.removesuffix("_root.nwk")
                requests = scan.requests.pop(family, None)
                if requests:
                    yield archive.read(member), family_members(family), requests

        chunks = ((chunk,) for chunk in batched(items(), 64))
        for tested, support in _map(pool, _observe_batch, chunks, workers):
            scan.tested.update(tested)
            scan.support.update(support)
    scan.requests.clear()


WEIGHT_FIELDS = ("species_event_id", "branch_id", "reference", "target", "repeated_depth",
                 "reference_quality", "window_coverage", "supporting_contigs", "replication",
                 "depth_1og", "depth_3og", "stability", "weight", "target_share")
CONSENSUS_FIELDS = ("species_event_id", "branch_id", "weighted_status", "weighted_depth",
                    "leading_depth", "leading_share", "min_supporting_references", "weighted_distribution")


def _repeated_peak(maxima, index):
    top = nlargest(2, (v[index] for v in maxima))
    return top[1] if len(top) == 2 and top[1] else "NA"


def weight_comparisons(pairs, windows, quality):
    """Score the selected directions only after reserve selection. Retain missing comparisons."""
    peaks = defaultdict(lambda: defaultdict(lambda: [0, 0, 0]))
    for row in windows:
        by_contig = peaks[row["reference"], row["target"]]
        values = by_contig[row["reference_contig"]]
        for i, field in enumerate(("depth_1og", "depth_2og", "depth_3og")):
            values[i] = max(values[i], row[field])
    weights = []
    totals = Counter()
    for row in pairs:
        ref, target = row["reference"], row["target"]
        depth = row["repeated_depth"]
        maxima = peaks[ref, target].values()
        low, high = (_repeated_peak(maxima, i) for i in (0, 2))
        count = sum(v[1] >= depth for v in maxima) if depth != "NA" else 0
        replication = 1 - 1 / count if count else 0
        stability = (1 + (low == depth) + (high == depth)) / 3 if count else 0
        coverage = row["covered"] / row["windows"] if row["windows"] else 0
        q = quality[ref]["quality"]
        weight = q * coverage * replication * stability
        totals[row["species_event_id"], target] += weight
        weights.append(dict(species_event_id=row["species_event_id"], branch_id=row["branch_id"],
                            reference=ref, target=target, repeated_depth=depth, reference_quality=q,
                            window_coverage=coverage, supporting_contigs=count, replication=replication,
                            depth_1og=low, depth_3og=high, stability=stability, weight=weight))
    for row in weights:
        total = totals[row["species_event_id"], row["target"]]
        row["target_share"] = row["weight"] / total if total else 0
    return weights


def depth_consensus(branches, weights):
    """Require a replicated majority for each sampled daughter. Never pool away a conflict."""
    panels = defaultdict(lambda: defaultdict(Counter))
    refs = defaultdict(set)
    for row in weights:
        event, target, depth = row["species_event_id"], row["target"], row["repeated_depth"]
        votes = panels[event][target]
        if row["target_share"]:
            votes[depth] += row["target_share"]
            refs[event, target, depth].add(row["reference"])

    for row in branches:
        event = row["species_event_id"]
        targets = panels[event]
        result = dict(species_event_id=event, branch_id=row["branch_id"], weighted_status=row["depth_status"],
                      weighted_depth="NA", leading_depth="NA", leading_share="NA",
                      min_supporting_references=0, weighted_distribution="")
        if not targets:
            yield result
            continue
        if not all(targets.values()):
            result["weighted_status"] = "insufficient"
            yield result
            continue
        # Every target represents one sampled daughter. Each gets the same total mass.
        pooled = Counter()
        leaders = set()
        for votes in targets.values():
            pooled.update(votes)
            leaders.add(next((d for d, share in votes.items() if share > .5 + 1e-12), None))
        result["weighted_distribution"] = ",".join(
            f"{d}:{pooled[d] / len(targets):.12g}" for d in sorted(pooled))
        if None in leaders:
            result["weighted_status"] = "no_majority"
        elif len(leaders) > 1:
            result["weighted_status"] = "target_conflict"
        else:
            depth, = leaders
            count = min(len(refs[event, t, depth]) for t in targets)
            result.update(leading_depth=depth, leading_share=pooled[depth] / len(targets),
                          min_supporting_references=count)
            if depth == 1:
                result["weighted_status"] = "unresolved"
            elif count < 2:
                result["weighted_status"] = "one_reference"
            else:
                result.update(weighted_depth=depth, weighted_status="replicated")
        yield result


def with_consensus(branches, consensus):
    """Older evidence and manual runs have only the unweighted branch table."""
    if not consensus:
        return branches
    by_clade = {r["species_event_id"]: r for r in consensus}
    if len(by_clade) != len(consensus) or by_clade.keys() != {r["species_event_id"] for r in branches}:
        raise ValueError("Weighted and unweighted depth branches must match")
    return [{**row, **by_clade[row["species_event_id"]]} for row in branches]


def reserve_reasons(pairs):
    calls = defaultdict(set)
    for row in pairs:
        calls[row["branch_id"]].add(row["repeated_depth"])
    reasons = {}
    for branch, depths in calls.items():
        if "NA" in depths:
            reasons[branch] = "insufficient"
        elif len(depths) > 1:
            reasons[branch] = "discordant"
        elif depths == {1}:
            reasons[branch] = "unresolved"
    return reasons


def run(plan, output, cpus, tree, primary, members, family_key, family_members, write_table):
    """Rank first, measure comparisons, then open at most one reserve per branch."""
    sources = plan.get("depth_genomes", {})
    if not sources:
        for genome in plan["genomes"]:
            name = genome["species"]
            base = output / "self_synteny" / name
            sources[name] = dict(bed=str(base / "self.bed"), protein=str(base / "self.pep"))
    workers = min(cpus, len(sources))
    # Tool libraries can already own threads. Start a clean interpreter for each worker.
    executor = ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn")) if workers > 1 else nullcontext()
    with executor as pool:
        return _run_panel(plan, output, cpus, tree, primary, members, family_key, family_members,
                          write_table, sources, pool, workers)


def _run_panel(plan, output, cpus, tree, primary, members, family_key, family_members,
               write_table, sources, pool, workers):
    from hashlib import sha256

    beds = {}
    supported = any(r.get("age_assessment", r.get("assessment")) == "supported" for r in primary)
    quality = genome_quality(sources, members, beds=beds if supported else None, family_key=family_key,
                             pool=pool, workers=workers)
    panels, audit = select(tree, primary, quality)
    selected = {sp for refs, targets in panels.values() for sp in (*refs, *targets)}
    beds = {sp: beds[sp] for sp in selected}
    # Gene IDs must begin with species + "_", so only overlapping prefixes can collide.
    for sp in sorted(selected):
        for i, char in enumerate(sp):
            if char == "_" and sp[:i] in beds and not beds[sp[:i]].keys().isdisjoint(beds[sp]):
                raise ValueError(f"Cross-synteny BED gene IDs are shared between species: {sp}")
    write_table(output / "depth_genomes.tsv", quality.values(), QUALITY_FIELDS)
    write_table(output / "depth_selection.tsv", audit, PLAN_FIELDS)
    cache = {(r["species_a"], r["species_b"]): r for r in plan.get("depth_pairs", ())}
    comparisons = []
    scan = DepthScan(tree, [], members, family_key)

    def measure(reasons=None):
        requested, missing = [], {}
        for branch, (refs, targets) in panels.items():
            if reasons is not None and branch not in reasons:
                continue
            for ref in refs[:2] if reasons is None else refs[2:]:
                for target in targets:
                    pair = ref, target
                    requested.append((branch, ref, target))
                    if pair in cache:
                        cached = cache[pair]
                        for side, sp in (("bed_a", ref), ("bed_b", target)):
                            old, new = cached[side], sources[sp]["bed"]
                            if old != new and Path(old).read_bytes() != Path(new).read_bytes():
                                raise ValueError(f"Cached depth BED differs from selected coordinates: {ref} {target}")
                    else:
                        key = sha256(f"{ref}\0{target}".encode()).hexdigest()[:20]
                        missing[pair] = output / "depth_anchors" / key
        if not requested:
            return False
        computed = compute_missing(sources, missing, cpus)
        pairs = []
        for branch, ref, target in requested:
            cached = cache.get((ref, target))
            if cached:
                anchors = Path(cached["anchors"])
                recorded = str(anchors)
                digest = plan["input_hashes"][recorded]
            else:
                anchors = computed[ref, target]
                recorded = str(anchors.relative_to(output))
                digest = sha256(anchors.read_bytes()).hexdigest()
            pairs.append(dict(species_a=ref, species_b=target, bed_a=sources[ref]["bed"],
                              bed_b=sources[target]["bed"], anchors=str(anchors)))
            comparisons.append(dict(branch_id=branch, reference=ref, target=target,
                                    round=1 if reasons is None else 2,
                                    reason="primary" if reasons is None else reasons[branch],
                                    source="supplied" if cached else "computed", anchors=recorded, sha256=digest))
        args = ((p["anchors"], beds[p["species_a"]], beds[p["species_b"]]) for p in pairs)
        scan.add_pairs(pairs, _map(pool, tracks, args, workers))
        _observe_requests(scan, plan["gene_trees"], family_members, pool, workers)
        return True

    measure()
    tables = scan.results(primary)
    reasons = reserve_reasons(next(rows for name, rows, _ in tables if name == "depth_pairs"))
    if reasons and measure(reasons):
        del tables
        tables = scan.results(primary)
    write_table(output / "depth_comparisons.tsv", comparisons, COMPARISON_FIELDS)
    data = {name: rows for name, rows, _ in tables}
    weights = weight_comparisons(data["depth_pairs"], data["depth_windows"], quality)
    consensus = list(depth_consensus(data["depth_branches"], weights))
    return (*tables, ("depth_weights", weights, WEIGHT_FIELDS), ("depth_consensus", consensus, CONSENSUS_FIELDS))
