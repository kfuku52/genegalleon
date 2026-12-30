"""Filter derived genome prediction views without editing their sources."""

import argparse
import re
import shutil
from collections import defaultdict
from pathlib import Path
from urllib.parse import quote, unquote

import short_cds_policy as policy
from fasta_sequence_store import open_text


def features(lines):
    embedded = False
    for line in lines:
        if line.strip() == "##FASTA":
            embedded = True
        fields = line.rstrip("\r\n").split("\t")
        if embedded or line.startswith("#") or len(fields) != 9:
            yield line, None, {}, ()
            continue
        attrs = dict(item.split("=", 1) for item in fields[8].split(";") if "=" in item)
        parents = tuple(unquote(p) for p in attrs.get("Parent", "").split(",") if p)
        yield line, fields, {k: unquote(v) for k, v in attrs.items()}, parents


def prune(lines, withheld):
    """Remove withheld transcripts, their exclusive children and empty gene parents."""
    if not withheld:
        yield from lines
        return
    children = defaultdict(set)
    for line, fields, attrs, parents in features(lines):
        if line.strip() == "##FASTA":
            break
        if fields and fields[2].lower().endswith(("rna", "transcript")):
            for parent in parents:
                children[parent].add(attrs.get("ID"))
    removed = withheld | {gene for gene, tids in children.items() if tids <= withheld}
    # Files (including gzip) can be rewound. Refinement passes a reusable list.
    if hasattr(lines, "seek"):
        lines.seek(0)
    for line, fields, attrs, parents in features(lines):
        if fields and attrs.get("ID") in removed:
            continue
        if removed.intersection(parents):
            remaining = [p for p in parents if p not in removed]
            if not remaining:
                continue
            value = ",".join(quote(p, safe="._-:") for p in remaining)
            fields[8] = re.sub(r"(^|;)Parent=[^;]*", lambda m, value=value: m[1] + "Parent=" + value, fields[8])
            line = "\t".join(fields) + "\n"
        yield line


def evaluate(gff, genome_path, species, code, params, audit, *, primary=False, mapping=None):
    """Return short complete paths, keyed by transcript. Never infer provenance from length."""
    minimum = params.get("min_cds_nt", policy.DEFAULT_MIN_CDS_NT)
    if not minimum:
        return {}
    paths, genes, partial, evidence = {}, {}, set(), {}
    aliases = defaultdict(set)
    with open_text(Path(gff)) as stream:
        for line, f, attrs, parents in features(stream):
            if line.strip() == "##FASTA":
                break
            if not f:
                continue
            key = attrs.get("ID")
            if mapping and f[2] == mapping["feature"] and (alias := attrs.get(mapping["attribute"])):
                for owner in parents if f[2] == "CDS" else (key,):
                    aliases[owner].add(alias)
            if key and f[2].lower().endswith(("rna", "transcript")):
                genes[key] = parents
                support = {k: v for k, v in attrs.items() if k in (
                    "path_independent_donor_species_count", "support", "rescue_admission")}
                if support:
                    evidence[key] = support
            if (attrs.get("partial", "").lower() in {"true", "yes", "1"}
                    or "start_range" in attrs or "end_range" in attrs):
                partial.update(parents if f[2] == "CDS" else (key,))
            if f[2] != "CDS":
                continue
            if not primary and not policy.predicted_source(f[1]):
                # Never assemble a subset of a mixed-source coding path.
                partial.update(parents)
                continue
            for tid in parents:
                path = paths.setdefault(tid, dict(seqid=f[0], strand=f[6], cds=[], native_transcript_id=tid,
                                                  source=f[1], coverage=0, identity=0, frameshift=False))
                if (path["seqid"], path["strand"]) != (f[0], f[6]) or f[7] not in {"0", "1", "2"}:
                    partial.add(tid)
                    continue
                path["cds"].append([int(f[3]) - 1, int(f[4]), int(f[7])])
    short = [p for tid, p in paths.items() if tid not in partial and not partial.intersection(genes.get(tid, ()))
             and sum(b - a for a, b, _ in p["cds"]) < minimum]
    if not short:
        return {}
    from gene_model_catalog import indexed_genome
    from rescue_gene_models import validate_model

    withheld = {}
    with indexed_genome(genome_path) as genome:
        for path in short:
            tid = path["native_transcript_id"]
            checked = validate_model(path, genome, code, {"minimum_coverage": 0, "minimum_identity": 0})
            # Intron and alignment QC belong to their respective workflows.
            if set(checked["problems"]) & {"missing_start", "missing_stop", "internal_stop", "incomplete_frame",
                                           "invalid_phase", "assembly_gap_or_ambiguity", "no_cds"}:
                continue
            supplied = sum(b - a for a, b, _ in path["cds"])
            if not primary and supplied != len(checked["sequence"]):
                continue  # Do not reinterpret a partial input as a new complete prediction.
            source = "oriongeno_primary" if primary else "input:" + path["source"]
            if not policy.allows(params, species, source, checked, audit, support=evidence.get(tid)):
                owners = {tid, *genes.get(tid, ())}
                identifiers = set().union(*(aliases[owner] for owner in owners))
                withheld[tid] = (identifiers or owners, checked["sequence"])
    return withheld


def filtered_lines(path, withheld):
    with open_text(Path(path)) as stream:
        yield from prune(stream, set(withheld))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    policy.add_arguments(parser)
    parser.add_argument("--species", required=True)
    parser.add_argument("--genome", type=Path, required=True)
    parser.add_argument("--gff", type=Path, required=True)
    parser.add_argument("--genetic-code", type=int, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    params = policy.freeze(args.min_cds_nt, args.short_cds_exceptions)
    if args.output.resolve() in {args.gff.resolve(), args.genome.resolve()}:
        parser.error("Use a separate derived GFF path")
    audit = []
    withheld = evaluate(args.gff, args.genome, args.species, args.genetic_code, params, audit, primary=True)
    policy.write(args.output.parent, audit)
    if withheld:
        with args.output.open("w") as output:
            output.writelines(filtered_lines(args.gff, withheld))
    else:
        shutil.copyfile(args.gff, args.output)


if __name__ == "__main__":
    main()
