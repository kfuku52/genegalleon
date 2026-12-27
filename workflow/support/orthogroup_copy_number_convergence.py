#!/usr/bin/env python3
"""Search individual orthogroups for concordant changes on a subset of foreground stems."""

import argparse
import csv
import hashlib
import json
import sys
from contextlib import nullcontext
from decimal import Decimal, InvalidOperation
from pathlib import Path
from tempfile import TemporaryFile

import numpy as np
import pandas as pd
from nwkit.file_paths import validate_outputs_do_not_replace_inputs
from nwkit.output_transaction import output_transaction
from nwkit.rooting_state import require_rooted
from nwkit.util import read_tree
from scipy.stats import false_discovery_control

SUPPORT = Path(__file__).resolve().parent
if str(SUPPORT) not in sys.path:
    sys.path.insert(0, str(SUPPORT))

from copy_number_convergence import SCORE_DECIMALS, StemPool, branch_support, scan, select_auto, step_up_cutoff
from copy_number_convergence_null import FREQUENCIES, RATES, Phylogeny, simulate_stems
from orthogroup_copy_number_trait_selection import load_species_table, read_table
from species_trait_contract import metadata_path, select_analysis_traits
from species_trait_schema import MISSING, schema_path
from species_trait_schema import read_table as read_species_tsv

MAX_COUNT = 2**53  # Binary64 represents every integer through this value exactly.


def load_tree(path):
    tree = read_tree(path, "auto", True, quiet=True)
    require_rooted(tree, "Copy-number convergence requires a rooted species tree.")
    # Canonical postorder makes even the random stream invariant to sister swaps.
    keys = {}
    names = set()
    for node in tree.traverse("postorder"):
        if node is not tree and (node.dist is None or not np.isfinite(node.dist) or node.dist <= 0):
            raise ValueError("Every non-root edge needs a finite positive branch length.")
        if not node.children:
            name = (node.name or "").replace(" ", "_")
            if not (node.name or "").strip() or name in names:
                raise ValueError("Species-tree tip names must be unique and non-empty after normalization.")
            names.add(name)
            keys[node] = 1, name
        else:
            if len(node.children) != 2:
                raise ValueError("Expected a bifurcating species tree.")
            a, b = node.children
            keys[node] = keys[a][0] + keys[b][0], min(keys[a][1], keys[b][1])
    nodes = sorted(keys, key=keys.get)
    index = {node: i for i, node in enumerate(nodes)}
    children = [tuple(sorted(index[c] for c in node.children)) for node in nodes if node.children]
    return Phylogeny(tuple(sorted(names)), children, np.array([node.dist for node in nodes[:-1]]))


def _exact_integers(raw, maximum, message):
    """Validate each distinct count or binary label once, before conversion to model floats."""
    codes, numeric_texts = pd.factorize(raw.to_numpy(dtype=object).ravel(), use_na_sentinel=False)
    values = np.empty(len(numeric_texts), dtype=float)
    for i, numeric_text in enumerate(numeric_texts):
        # Decimal silently drops even misplaced underscores.
        if not isinstance(numeric_text, str) or "_" in numeric_text:
            raise ValueError(message)
        try:
            number = Decimal(numeric_text)
        except InvalidOperation as exc:
            raise ValueError(message) from exc
        if not number.is_finite() or not 0 <= number <= maximum or number != number.to_integral_value():
            raise ValueError(message)
        values[i] = int(number)
    return values[codes].reshape(raw.shape)


def load_counts(path, names):
    table = read_table(path)
    if (
        table.empty
        or "Orthogroup" not in table
        or table.Orthogroup.str.strip().eq("").any()
        or table.Orthogroup.duplicated().any()
    ):
        raise ValueError("Expected a nonempty matrix with unique non-empty Orthogroup IDs.")
    counts = table.set_index("Orthogroup").drop(columns=["besthit_0.95"], errors="ignore")
    counts.columns = counts.columns.str.replace(" ", "_", regex=False)
    if sorted(counts.columns) != list(names):
        raise ValueError("Copy-number columns must match all tree tips exactly once after normalization.")
    values = _exact_integers(
        counts.loc[:, list(names)], MAX_COUNT, f"Expected finite nonnegative integer counts at most {MAX_COUNT}."
    )
    return counts.index.tolist(), values


def load_foreground(path, trait, names):
    selected, audit = select_analysis_traits(path, trait)
    if audit["selection"] != "explicit" or audit["selected"] != [trait]:
        raise ValueError("Specify exactly one binary trait column.")
    if audit["traits"][trait].get("role") == "observation":
        raise ValueError("GBIF observations cannot define biological foregrounds.")
    traits = load_species_table(path, selected)
    if not set(names) <= set(traits.index):
        raise ValueError("Trait table must cover every tree species.")
    raw = traits.loc[list(names), trait]
    message = "Expected a complete binary trait with both 0 and 1."
    if raw.isin(MISSING).any():
        raise ValueError(message)
    response = _exact_integers(raw, 1, message)
    if set(response) != {0, 1}:
        raise ValueError(message)
    return response, audit


def load_sources(path, names):
    """Validate and fingerprint the same TSV bytes, without interpreting BUSCO fields."""
    try:
        payload, header, rows = read_species_tsv(path)
    except (ValueError, csv.Error) as exc:
        raise ValueError(f"Invalid quality TSV (expected species and source_type columns): {exc}") from exc
    if "source_type" not in header[1:]:
        raise ValueError("Quality table requires source_type after the species key.")
    if not rows or any(not row[0].strip() for row in rows):
        raise ValueError("Expected a non-empty quality table with non-empty species keys.")
    quality = load_species_table(path, pd.DataFrame(rows, columns=header))
    if not set(names) <= set(quality.index):
        raise ValueError("Quality table must cover every tree species.")
    source = quality.loc[list(names), "source_type"]
    if not source.isin(["genome", "transcriptome"]).all():
        raise ValueError("Quality source_type must be genome or transcriptome for every tree species.")
    return source.eq("transcriptome").to_numpy(dtype=bool), hashlib.sha256(payload).hexdigest()


def support_sizes(args, clades):
    if clades < 2:
        raise ValueError("Convergence requires at least two maximal foreground clades.")
    if args.support_sizes in (None, "auto"):
        minimum = 2 if args.min_support is None else args.min_support
        if not 2 <= minimum <= clades:
            raise ValueError(f"Expected minimum support between 2 and {clades} foreground clades.")
        return list(range(minimum, clades + 1))
    try:
        sizes = [int(item) for item in args.support_sizes.split(",")]
    except ValueError as exc:
        raise ValueError("Expected comma-separated integer support sizes.") from exc
    if not sizes or min(sizes) < 2 or max(sizes) > clades or len(set(sizes)) != len(sizes):
        raise ValueError(f"Expected distinct support sizes between 2 and {clades} foreground clades.")
    return sorted(sizes)


def write_results(
    files, tree, foreground, ids, counts, sizes, pool, support_rule, *, auto_alpha=None, auto_adjustment="bh"
):
    edges = list(foreground)
    tip_index = {name: i for i, name in enumerate(tree.names)}
    positions = [[tip_index[name] for name in tips] for tips in foreground.values()]
    pd.DataFrame(
        [
            dict(lineage_id=i, descendant_tips=json.dumps(tips), n_tips=len(tips), branch_length=tree.lengths[edge])
            for i, (edge, tips) in enumerate(foreground.items(), 1)
        ]
    ).to_csv(files["foreground.tsv"], sep="\t", index=False)

    results = []
    auto = auto_alpha is not None
    cutoff = None
    with (
        files["components.tsv"].open("w", encoding="utf-8", newline="") as tests,
        files["stem_changes.tsv"].open("w", encoding="utf-8", newline="") as changes,
        TemporaryFile("w+", dir=files["components.tsv"].parent, encoding="utf-8") if auto else nullcontext() as spool,
    ):
        stems = csv.writer(changes, delimiter="\t", lineterminator="\n")
        stems.writerow(
            ["Orthogroup", "lineage_id", "descendant_counts", "delta_log1p", "score", "raw_score", "parsimony_gap"]
        )
        # Bound working storage independently of the catalog size.
        for start in range(0, len(ids), 256):
            batch = branch_support(tree, counts[start : start + 256], support_rule)
            for row, (effect, raw, gap, score) in enumerate(zip(*batch, strict=True), start):
                summary, components = scan(score, pool, sizes, auto)
                if not results:
                    writer = csv.DictWriter(tests, ["Orthogroup", *components[0]], delimiter="\t", lineterminator="\n")
                    writer.writeheader()
                results.append(dict(Orthogroup=ids[row], **summary))
                if auto:
                    # The OG cutoff is unknown until the whole catalog is scored.
                    # Replay one block per OG without refitting or simulating again.
                    spool.write(json.dumps(components, separators=(",", ":")) + "\n")
                else:
                    for component in components:
                        writer.writerow(dict(Orthogroup=ids[row], **component))
                for i, edge in enumerate(edges):
                    copies = [int(counts[row, j]) for j in positions[i]]
                    stems.writerow(
                        [ids[row], i + 1, json.dumps(copies), effect[edge], score[edge], raw[edge], int(gap[edge])]
                    )
        if auto:
            cutoff = step_up_cutoff([r["p"] for r in results], auto_alpha, auto_adjustment)
            spool.seek(0)
            for result, line in zip(results, spool, strict=True):
                components = json.loads(line)
                result.update(select_auto(components, cutoff))
                for component in components:
                    writer.writerow(dict(Orthogroup=result["Orthogroup"], **component))
    results = pd.DataFrame(results)
    for method in ("bh", "by"):
        results[method] = false_discovery_control(results.p, method=method)
    results.to_csv(files["results.tsv"], sep="\t", index=False)
    return cutoff


def run(args):
    if args.replicates < 2 or args.seed < 0:
        raise ValueError("Expected at least two replicates and a nonnegative seed.")
    if args.support_sizes not in (None, "auto") and args.min_support is not None:
        raise ValueError("--min-support is not allowed with explicit numeric --support-sizes.")
    auto_alpha = getattr(args, "auto_alpha", None)
    auto_adjustment = getattr(args, "auto_adjustment", None)
    if args.support_sizes == "auto":
        if auto_alpha is None:
            auto_alpha = 0.05
        if not 0 < auto_alpha < 1:
            raise ValueError("Expected --auto-alpha strictly between 0 and 1.")
    elif auto_alpha is not None or auto_adjustment is not None:
        raise ValueError("--auto-alpha and --auto-adjustment require --support-sizes auto.")
    auto_adjustment = auto_adjustment or "bh"
    inputs = [("tree", args.tree), ("copy_number", args.copy_number), ("traits", args.traits)]
    quality = getattr(args, "quality", None)
    if quality is not None:
        inputs.append(("quality", quality))
    for path in (schema_path(args.traits), metadata_path(Path(args.traits))):
        if path.exists():
            inputs.append((path.name, str(path)))
    filenames = ("results.tsv", "components.tsv", "foreground.tsv", "stem_changes.tsv", "randomization.tsv")
    targets = [Path(args.outdir) / name for name in filenames]
    validate_outputs_do_not_replace_inputs(inputs, [(target.name, str(target)) for target in targets])
    tree = load_tree(args.tree)
    ids, counts = load_counts(args.copy_number, tree.names)
    response, audit = load_foreground(args.traits, args.trait, tree.names)
    foreground = tree.foreground(response)
    sizes = support_sizes(args, len(foreground))
    target = int(response.sum()), len(foreground)
    sampling = {}
    if quality is not None:
        transcriptome, quality_sha256 = load_sources(quality, tree.names)
        target += (int(response[transcriptome].sum()),)
        sampling["transcriptome"] = transcriptome
    pool = StemPool(list(foreground), simulate_stems(tree, target, args.replicates, args.seed, **sampling))
    matches = int(pool.weights[pool.row]) - 1
    settings = dict(
        trait=args.trait,
        species=len(tree.names),
        positive_tips=target[0],
        foreground_clades=target[1],
        orthogroups=len(ids),
        support_sizes=",".join(map(str, sizes)),
        replicates=args.replicates,
        seed=args.seed,
        null_matches_observed=matches,
        distinct_null_patterns=len(pool.weights) - int(matches == 0),
        p_floor=(matches + 1) / pool.total,
        mean_tree_height=tree.height,
        score_model="brownian_log1p",
        support_rule=args.support_rule,
        null_model="conditional_binary_ctmc",
        calibration="inclusive_min_p",
        rates=json.dumps(RATES),
        frequencies=json.dumps(FREQUENCIES),
        score_decimals=SCORE_DECIMALS,
        table_sha256=audit["table_sha256"],
        schema_sha256=audit.get("schema_sha256", ""),
        metadata_sha256=audit.get("metadata_sha256", ""),
    )
    if quality is not None:
        n_tx = int(transcriptome.sum())
        settings.update(
            null_model="conditional_binary_ctmc_by_source",
            quality_sha256=quality_sha256,
            genome_tips=len(tree.names) - n_tx,
            transcriptome_tips=n_tx,
            positive_genome_tips=target[0] - target[2],
            positive_transcriptome_tips=target[2],
        )
    with output_transaction(targets, create_parents=True) as staged:
        files = {target.name: Path(staged[target]) for target in targets}
        cutoff = write_results(
            files,
            tree,
            foreground,
            ids,
            counts,
            sizes,
            pool,
            args.support_rule,
            auto_alpha=auto_alpha,
            auto_adjustment=auto_adjustment,
        )
        if auto_alpha is not None:
            settings.update(
                support_mode="auto", auto_alpha=auto_alpha, auto_adjustment=auto_adjustment, auto_cutoff=cutoff
            )
        pd.DataFrame([settings]).to_csv(files["randomization.tsv"], sep="\t", index=False)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--copy-number", required=True, help="Prepared orthogroup_copy_number.tsv matrix.")
    parser.add_argument("--tree", required=True, help="Rooted bifurcating Newick tree with positive branch lengths.")
    parser.add_argument("--traits", required=True, help="Species-trait TSV.")
    parser.add_argument("--trait", required=True, help="One complete 0/1 foreground column.")
    parser.add_argument(
        "--quality",
        metavar="PATH",
        help="Also fix positive tip counts by source. Supply a TSV with species first and source_type "
        "(genome or transcriptome). BUSCO fields are ignored.",
    )
    parser.add_argument(
        "--support-sizes",
        help="Distinct clade counts to search in both directions (e.g. 5,6), or auto to select the largest "
        "size passing the joint search and catalog cutoff. Otherwise report all minimum-P winners.",
    )
    parser.add_argument(
        "--min-support",
        type=int,
        help="Search from this many clades through all clades (default 2). Allowed with auto or without --support-sizes.",
    )
    parser.add_argument(
        "--auto-alpha", type=float, help="Catalog level for auto only, strictly between 0 and 1 (default 0.05)."
    )
    parser.add_argument(
        "--auto-adjustment", choices=("bh", "by"), help="Catalog step-up adjustment for auto only (default bh)."
    )
    parser.add_argument(
        "--support-rule",
        choices=("wagner", "brownian"),
        default="wagner",
        help="Require Brownian direction to be possible under Wagner parsimony (default: wagner). "
        "Use brownian for an unscreened sensitivity analysis.",
    )
    parser.add_argument("--replicates", type=int, default=9999, help="Conditional null draws (default 9999).")
    parser.add_argument("--seed", type=int, default=986101, help="Nonnegative random seed (default 986101).")
    parser.add_argument("--outdir", required=True, help="Directory for the five result tables.")
    try:
        run(parser.parse_args(argv))
    except (ValueError, OSError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
