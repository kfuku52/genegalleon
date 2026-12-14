"""Review shared introns and omit independently represented rows in a GFF3 export."""

import gzip
import hashlib
import json
import tempfile
from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations, pairwise
from pathlib import Path
from urllib.parse import unquote

_SAFE_INTRON_ATTRIBUTES = {"ID", "Parent", "gene_id", "transcript_id", "locus_tag"}
_TRANSCRIPTS = {"mRNA", "transcript"}
_FEATURES = _TRANSCRIPTS | {"exon", "CDS", "intron"}


@dataclass(frozen=True)
class Intron:
    line: int
    parents: tuple[str, ...]
    safe_attributes: bool


def _read(path):
    return (gzip.open if path.suffix == ".gz" else open)(path, "rt", encoding="utf-8", newline="")


def _attributes(text):
    attributes = defaultdict(list)
    for token in text.rstrip("\r\n").split(";"):
        key, sep, value = token.partition("=")
        if sep:
            attributes[unquote(key)].extend(unquote(item) for item in value.split(","))
    return attributes


def _index(source):
    axes = defaultdict(list)
    introns = defaultdict(list)
    exons, coding = defaultdict(list), defaultdict(list)
    digest = hashlib.sha256()
    embedded = False
    with _read(source) as stream:
        for line_no, line in enumerate(stream, 1):
            digest.update(line.encode())
            if line.rstrip("\r\n") == "##FASTA":
                embedded = True
            if embedded or not line.strip() or line.startswith("#"):
                continue
            seqid, _, kind, start, end, _, strand, phase, raw = line.split("\t")
            if kind not in _FEATURES:
                continue
            start, end = int(start), int(end)
            if start < 1 or start > end:
                raise ValueError(f"Invalid GFF3 interval at line {line_no}")
            attrs = _attributes(raw)
            axis = seqid, strand
            parents = tuple(dict.fromkeys(attrs["Parent"]))
            if kind in _TRANSCRIPTS and len(attrs["ID"]) == 1:
                if not attrs.keys() & {"exception", "trans_splicing", "circular_RNA"}:
                    axes[attrs["ID"][0]].append((axis, parents))
            elif kind == "intron":
                introns[axis, start, end].append(Intron(
                    line_no, parents, bool(parents) and not (attrs.keys() - _SAFE_INTRON_ATTRIBUTES)
                ))
            else:
                for parent in parents:
                    if kind == "exon":
                        exons[axis, parent].append((start, end))
                    elif kind == "CDS":
                        coding[axis, parent].append((start, end, phase))
    return axes, introns, exons, coding, digest.hexdigest()


def _contained_frame(outer, inner, strand):
    """Return the frame difference if every inner coding base is contained."""
    if not outer or not inner:
        return None
    outer = sorted(outer)
    differences = set()
    for a, b, phase in inner:
        covering = [part for part in outer if part[0] <= a and b <= part[1]]
        if len(covering) != 1:
            return None
        x, y, other_phase = covering[0]
        if phase not in {"0", "1", "2"} or other_phase not in {"0", "1", "2"}:
            return "unknown"
        shift = a - x if strand == "+" else y - b
        differences.add((shift + int(phase) - int(other_phase)) % 3)
    return "mixed" if len(differences) != 1 else "different" if differences.pop() else "same"


def _review(axes, introns, exons, coding):
    @lru_cache(None)
    def exon_introns(axis, transcript):
        spans = sorted(set(exons[axis, transcript]))
        if any(left[1] >= right[0] for left, right in pairwise(spans)):
            return set()
        return {(left[1] + 1, right[0] - 1) for left, right in pairwise(spans) if left[1] + 1 < right[0]}

    def transcript_gene(axis, transcript):
        rows = axes.get(transcript, ())
        if len(rows) == 1 and rows[0][0] == axis and len(rows[0][1]) == 1:
            return rows[0][1][0]
        return None

    sites, pairs, omitted = [], defaultdict(list), set()
    for (axis, start, end), rows in sorted(introns.items()):
        if len(rows) < 2:
            continue
        parents = sorted({parent for row in rows for parent in row.parents})
        genes = {parent: transcript_gene(axis, parent) for parent in parents}
        backed = {parent for parent in parents if genes[parent] and (start, end) in exon_introns(axis, parent)}
        safe = axis[1] in {"+", "-"} and all(
            row.safe_attributes and set(row.parents) <= backed for row in rows
        )
        if safe:
            omitted.update(row.line for row in rows)
        sites.append(dict(seqid=axis[0], strand=axis[1], start=start, end=end, transcripts=parents,
                          exon_supported=sorted(backed), intron_lines=[row.line for row in rows],
                          action="omit_redundant_rows" if safe else "retain_for_review"))
        for a, b in combinations(sorted(backed), 2):
            if genes[a] != genes[b]:
                pairs[axis, a, b].append([start, end])
    reviews = []
    for (axis, a, b), sites_for_pair in sorted(pairs.items()):
        genes = [transcript_gene(axis, name) for name in (a, b)]
        cs_a, cs_b = coding[axis, a], coding[axis, b]
        bp = [sum(y - x + 1 for x, y, _ in cs) for cs in (cs_a, cs_b)]
        outer, inner = (a, b) if bp[0] >= bp[1] else (b, a)
        frame = _contained_frame(coding[axis, outer], coding[axis, inner], axis[1])
        reviews.append(dict(seqid=axis[0], strand=axis[1], genes=genes, transcripts=[a, b],
                            shared_introns=sites_for_pair, coding_bp=bp,
                            contained_transcript=inner if frame else None, contained_cds_frame=frame))
    return sites, reviews, omitted


def curate(source, output):
    source, output = Path(source).resolve(strict=True), Path(output).absolute()
    if output.exists():
        raise FileExistsError(f"Use a new output directory: {output}")
    axes, introns, exons, coding, expected = _index(source)
    sites, pairs, omitted = _review(axes, introns, exons, coding)
    digest = hashlib.sha256()
    with tempfile.TemporaryDirectory(prefix=".shared-introns-", dir=output.parent) as scratch:
        stage = Path(scratch) / "output"
        stage.mkdir()
        with _read(source) as stream, (stage / "annotation.gff3").open("w", encoding="utf-8", newline="") as dest:
            for line_no, line in enumerate(stream, 1):
                digest.update(line.encode())
                if line_no not in omitted:
                    dest.write(line)
        if digest.hexdigest() != expected:
            raise ValueError(f"Input GFF3 changed during curation: {source}")
        report = dict(schema=1, source=str(source), source_text_sha256=expected,
                      omitted_rows=len(omitted), shared_sites=sites, candidate_pairs=pairs)
        (stage / "shared-introns.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        stage.rename(output)
    return report
