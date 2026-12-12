"""Derive WGD observation probabilities from protein-mode BUSCO reports."""

import hashlib
import re
from pathlib import Path

if __package__:
    from .busco_quality_metadata import parse_short_summary
    from .fasta_sequence_store import open_text
    from .pairwise_synteny import digest
    from .wgd_evidence import read_table
else:
    from busco_quality_metadata import parse_short_summary
    from fasta_sequence_store import open_text
    from pairwise_synteny import digest
    from wgd_evidence import read_table


PROXIES = ("complete", "complete+fragmented")
MANIFEST_FIELDS = ("leaf_name", "protein_fasta", "protein_sha256", "short_summary")
COUNT_LABELS = {
    "complete": "Complete BUSCOs (C)",
    "single_copy": "Complete and single-copy BUSCOs (S)",
    "duplicated": "Complete and duplicated BUSCOs (D)",
    "fragmented": "Fragmented BUSCOs (F)",
    "missing": "Missing BUSCOs (M)",
    "markers": "Total BUSCO groups searched",
}
AUDIT_FIELDS = (
    "leaf_name", "detection_probability", "proxy", "lineage", "lineage_date",
    "mode", "busco_version", *COUNT_LABELS, "protein_fasta", "protein_sha256",
    "short_summary", "short_summary_sha256", "busco_input", "proxy_probability", "apply_busco",
)


def short_summary(raw, path):
    text = raw.decode("utf-8-sig").replace("\r\n", "\n")
    parsed = parse_short_summary(text, path)
    if parsed["mode"] not in {"proteins", "euk_prot", "prok_prot"}:
        raise ValueError(f"Protein-mode BUSCO is required for WGD detection: {path}")
    date = re.search(r"Creation date:\s*([^,\s)]+)", text)
    if not (parsed["lineage"] and parsed["busco_version"] and date):
        raise ValueError(f"BUSCO lineage, lineage date and version are required: {path}")
    sources = re.findall(r"^#[ \t]*Summarized benchmarking in BUSCO notation for file[ \t]+(.+)$",
                         text, re.MULTILINE)
    if len(sources) != 1 or not sources[0].strip():
        raise ValueError(f"Expected one BUSCO input filename in {path}")

    counts = {}
    for field, label in COUNT_LABELS.items():
        matches = re.findall(rf"^\s*(\d+)[ \t]+{re.escape(label)}[ \t]*$", text, re.MULTILINE)
        if len(matches) != 1:
            raise ValueError(f"Expected one {label} count in {path}")
        counts[field] = int(matches[0])
    c, s, d, f, m, n = counts.values()
    if c != s + d or n == 0 or c + f + m != n:
        raise ValueError(f"Inconsistent BUSCO marker counts: {path}")
    summary = re.search(
        r"C:([\d.]+)%\[S:([\d.]+)%,D:([\d.]+)%\],F:([\d.]+)%,M:([\d.]+)%,n:(\d+)", text
    )
    if not summary or int(summary[6]) != n:
        raise ValueError(f"Invalid BUSCO percentage summary or marker total: {path}")
    for reported, count in zip(summary.groups()[:5], (c, s, d, f, m), strict=True):
        rounding = 0.5 * 10 ** -len(reported.partition(".")[2])
        if abs(float(reported) - 100 * count / n) > rounding + 1e-9:
            raise ValueError(f"BUSCO percentages disagree with marker counts: {path}")
    return {key: parsed[key] for key in ("lineage", "mode", "busco_version")} | {
        "lineage_date": date[1], "busco_input": sources[0].strip(), **counts,
    }


def detection_rows(path, proxy, names):
    if proxy not in PROXIES:
        raise ValueError(f"Unsupported BUSCO detection proxy: {proxy!r}")
    manifest_hash = digest(path)
    rows = read_table(path)
    fields = set(rows[0]) if rows else set()
    if fields - {"apply_busco"} != set(MANIFEST_FIELDS) or any(not row[key] for row in rows for key in MANIFEST_FIELDS):
        raise ValueError(f"BUSCO detection manifest requires nonempty {', '.join(MANIFEST_FIELDS)} columns: {path}")
    if any(row.get("apply_busco", "1") not in {"0", "1"} for row in rows):
        raise ValueError(f"BUSCO detection manifest requires apply_busco to be 0 or 1: {path}")
    leaves = [row["leaf_name"] for row in rows]
    if sorted(leaves) != sorted(names):
        raise ValueError("BUSCO detection manifest must map every species-tree tip exactly once")

    inputs = {str(path): manifest_hash}
    results = []
    for row in sorted(rows, key=lambda row: row["leaf_name"]):
        protein = (path.parent / row["protein_fasta"]).resolve()
        summary = (path.parent / row["short_summary"]).resolve()
        if protein == summary or str(protein) in inputs or str(summary) in inputs:
            raise ValueError("BUSCO detection requires distinct protein FASTAs and short summaries")
        protein_hash = digest(protein)
        if row["protein_sha256"] != protein_hash:
            raise ValueError(f"Protein FASTA differs from BUSCO detection manifest: {protein}")
        raw = summary.read_bytes()
        summary_hash = hashlib.sha256(raw).hexdigest()
        quality = short_summary(raw, summary)
        # Container mounts can change the directory prefix of the recorded input.
        if Path(quality["busco_input"]).name != Path(row["protein_fasta"]).name:
            raise ValueError(f"BUSCO input filename does not match {row['protein_fasta']}: {summary}")
        apply_busco = int(row.get("apply_busco", "1"))
        numerator = quality["complete"]
        if proxy == "complete+fragmented":
            numerator += quality["fragmented"]
        if apply_busco and numerator == 0:
            raise ValueError(f"BUSCO detection probability must be positive: {summary}")
        probability = numerator / quality["markers"]
        inputs.update({str(protein): protein_hash, str(summary): summary_hash})
        results.append({
            "leaf_name": row["leaf_name"], "proxy": proxy, **quality,
            "apply_busco": apply_busco, "proxy_probability": probability,
            "detection_probability": probability if apply_busco else 1.0,
            "protein_fasta": str(protein), "protein_sha256": protein_hash,
            "short_summary": str(summary), "short_summary_sha256": summary_hash,
        })
    if len({(r["lineage"], r["lineage_date"], r["markers"]) for r in results}) != 1:
        raise ValueError("BUSCO detection requires the same lineage release and marker count for all tips")
    return results, inputs


def verify_counted_proteins(rows, members):
    for row in rows:
        name = row["leaf_name"]
        path = Path(row["protein_fasta"])
        prefix = name + "_"
        proteins = set()
        with open_text(path) as handle:
            for line in handle:
                if line.startswith(">"):
                    fields = line[1:].split(maxsplit=1)
                    if not fields:
                        raise ValueError(f"Missing protein FASTA identifier: {path}")
                    gene = fields[0]
                    if gene in proteins:
                        raise ValueError(f"Repeated protein FASTA identifier {gene}: {path}")
                    proteins.add(gene)
        if not proteins:
            raise ValueError(f"Empty protein FASTA: {path}")
        matched = set()
        for family in members:
            for gene in map(str.strip, filter(None, family[name].split(","))):
                source_id = gene if gene in proteins else gene.removeprefix(prefix)
                if source_id not in proteins or source_id in matched:
                    raise ValueError(f"Counted gene {gene} needs a unique match in {path}")
                matched.add(source_id)
