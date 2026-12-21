"""Cluster translated CDS and stream weighted NWKIT Ks estimates by family."""

import argparse
import csv
import io
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from multiprocessing import get_context
from pathlib import Path
from tempfile import TemporaryDirectory

from Bio import SeqIO
from cdskit.atomicio import atomic_text_writer, validate_distinct_paths
from cdskit.backalign import CDS_GAP_CHARS, backalign_sequence_strings, remove_gap_chars
from cdskit.mask import mask_sequence_string
from cdskit.pad import process_record_padding
from cdskit.translate import translate_sequence_string
from nwkit.ksdist import FIELDS, estimate_family
from nwkit.mapdnds_codon import alphabet

if __package__:
    from .fasta_sequence_store import fasta_records
    from .parallel_io import ordered_bounded_results
else:
    from fasta_sequence_store import fasta_records
    from parallel_io import ordered_bounded_results


def prepare_cds(name, sequence, code):
    seq = remove_gap_chars(sequence, CDS_GAP_CHARS).upper().replace("U", "T").replace("X", "N")
    if not seq or set(seq) - set("ACGTRYSWKMBDHVN"):
        raise ValueError(f"Invalid CDS for {name}")
    # CDS resolution already selected the reading frame, possibly from GFF
    # phase. Never run the minimum-stop frame search again.
    if len(seq) % 3:
        seq = process_record_padding(name, seq, code, "N", mode="preserve-frame", include_report=False)["new_seq"]
    protein = translate_sequence_string(seq, code, False)
    if protein.endswith("*"):
        seq, protein = seq[:-3], protein[:-1]
    # CDSKIT masks exactly the X and internal stop positions. Avoid a second
    # translation pass over clean sequences.
    if "X" in protein or "*" in protein:
        seq = mask_sequence_string(seq, code, "NNN", True, True)
        protein = protein.replace("*", "X")
    return seq, protein


def load_genes(cds, code):
    alphabet(code)
    genes = {}
    excluded = []
    for name, _, sequence in fasta_records(Path(cds)):
        if name in genes:
            raise ValueError(f"Duplicate CDS identifier: {name}")
        seq, protein = prepare_cds(name, sequence, code)
        genes[name] = seq, protein
        if not protein.strip("X"):
            excluded.append(name)
    if not genes:
        raise ValueError("No CDS records")
    # Retain every ID until duplicate detection is complete.
    if excluded:
        for name in excluded:
            del genes[name]
        print(f"Excluded {len(excluded)} CDS without translated residues", file=sys.stderr)
    if not genes:
        raise ValueError("No translated residues")
    return genes


def families(genes, work, threads, limit):
    # Use opaque IDs in third-party formats. DIAMOND writes the weighted ABC
    # graph directly, avoiding a dense similarity matrix or a hit table in RAM.
    names = {f"g{i}": name for i, name in enumerate(sorted(genes))}
    if len(names) < 2:
        return []
    with (work / "genes.faa").open("w") as stream:
        for key, name in names.items():
            stream.write(f">{key}\n{genes[name][1]}\n")
    options = ["--quiet", "--threads", str(threads), "--db", "self"]
    subprocess.run(["diamond", "makedb", "--in", "genes.faa", *options], cwd=work, check=True)
    subprocess.run(
        [
            "diamond",
            "blastp",
            "--query",
            "genes.faa",
            *options,
            "--evalue",
            "1e-10",
            "--max-target-seqs",
            "0",
            "--no-self-hits",
            "--outfmt",
            "6",
            "qseqid",
            "sseqid",
            "bitscore",
            "--out",
            "hits.abc",
        ],
        cwd=work,
        check=True,
    )
    if not (work / "hits.abc").stat().st_size:
        return []
    subprocess.run(
        ["mcl", "hits.abc", "--abc", "-I", "2.0", "-te", str(threads), "-o", "clusters.tsv"], cwd=work, check=True
    )
    groups = []
    seen = set()
    skipped = 0
    with (work / "clusters.tsv").open() as stream:
        for line in stream:
            ids = line.split()
            if not ids or any(i not in names or i in seen for i in ids) or len(set(ids)) != len(ids):
                raise ValueError("Invalid or duplicated MCL member")
            seen.update(ids)
            if len(ids) * (len(ids) - 1) // 2 > limit:
                skipped += 1
            elif len(ids) > 1:
                groups.append(sorted(names[i] for i in ids))
    if not seen:
        raise ValueError("MCL produced no clusters for a nonempty graph")
    if skipped:
        print(f"Excluded {skipped} families above {limit} pairs", file=sys.stderr)
    return sorted(groups, key=lambda group: (-len(group), group[0]))


def fit_family(records, code, limit):
    proteins = {f"p{i}": row[2] for i, row in enumerate(records)}
    aligned = proteins
    if len(set(proteins.values())) > 1:
        fasta = "".join(f">{k}\n{v}\n" for k, v in proteins.items())
        result = subprocess.run(
            ["mafft", "--auto", "--amino", "--thread", "1", "--quiet", "-"],
            input=fasta,
            stdout=subprocess.PIPE,
            text=True,
            check=True,
        )
        rows = list(SeqIO.parse(io.StringIO(result.stdout), "fasta"))
        aligned = {r.id: str(r.seq).upper() for r in rows}
        if len(rows) != len(proteins) or aligned.keys() != proteins.keys():
            raise ValueError("MAFFT returned unexpected protein identifiers")
    alignment = {}
    for i, (name, seq, protein) in enumerate(records):
        peptide = aligned[f"p{i}"]
        if peptide.replace("-", "") != protein:
            raise ValueError(f"MAFFT changed translated residues for {name}")
        # With no inserted gaps the verified CDS is already codon-aligned.
        alignment[name] = seq if peptide == protein else backalign_sequence_strings(seq, peptide, code, name, False)
    return estimate_family(alignment, code, limit)


def _pending_families(groups, workers):
    # Groups are largest first. Bound the queue by the number of genes in
    # three full-size jobs per worker. When sizes fall sharply, smaller jobs
    # can finish while ordered output waits for the first large family.
    budget = 3 * workers * len(groups[0])
    for i, group in enumerate(groups):
        budget -= len(group)
        if budget < 0:
            return i
    return len(groups)


def estimates(genes, groups, code, threads, limit):
    tasks = (([(name, *genes[name]) for name in group], code, limit) for group in groups)
    workers = min(threads, len(groups))
    if workers <= 1:
        for task in tasks:
            yield fit_family(*task)
        return

    # Pair-only jobs mostly wait for single-threaded MAFFT. Share imports
    # and sequences there. Use processes for families with many likelihood fits.
    pool = (
        ThreadPoolExecutor(max_workers=workers)
        if len(groups[0]) == 2
        else ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn"))
    )
    with pool:
        yield from ordered_bounded_results(pool, fit_family, tasks, max_pending=_pending_families(groups, workers))


def run(cds, outfile, code, threads, limit):
    if threads < 1 or limit < 1:
        raise ValueError("threads and max-pairwise must be positive")
    validate_distinct_paths([cds], [outfile])
    genes = load_genes(cds, code)
    with TemporaryDirectory(prefix="paralog-ks-") as tmp:
        groups = families(genes, Path(tmp), threads, limit)
    total = missing = 0
    with atomic_text_writer(outfile, newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=("Family", *FIELDS), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for i, rows in enumerate(estimates(genes, groups, code, threads, limit), 1):
            for row in rows:
                writer.writerow({"Family": f"GF{i:06d}", **row})
                total += 1
                missing += "Ks" not in row
    print(f"Paralog Ks: {len(groups)} families, {total} pairs, {missing} without estimates", file=sys.stderr)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cds", required=True, type=Path)
    parser.add_argument("--outfile", required=True, type=Path)
    parser.add_argument("--genetic-code", required=True, type=int)
    parser.add_argument("--threads", required=True, type=int)
    parser.add_argument("--max-pairwise", required=True, type=int)
    args = parser.parse_args()
    run(args.cds, args.outfile, args.genetic_code, args.threads, args.max_pairwise)
