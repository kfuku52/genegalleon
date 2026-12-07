#!/usr/bin/env python3
"""Pre-filter CDS taxonomy composition and HGT host-scaffold context.

Never infer origin from a best hit or treat an unresolved rank as compatible.
"""

import argparse
import gzip
import re
from collections import ChainMap, Counter
from pathlib import Path
from urllib.parse import unquote

import pandas as pd

RANKS = ("domain", "phylum", "class", "order", "family", "genus", "species")
GENE_TABLE_FIELDS = ("species", "gene_id", "scaffold", "locus_id", "count_unit", "rank", "host_taxid", "label")
METRICS = ("total_count", "compatible_count", "incompatible_count", "unresolved_count", "cds_id_count",
           "classified_fraction", "compatible_fraction", "compatible_all_fraction")
CONTEXT_COLUMNS = [f"host_scaffold_{background}{rank}_{metric}"
                   for background in ("", "background_") for rank in RANKS for metric in METRICS]
GENE_COLUMNS = ["host_scaffold_status", "host_scaffold_id", "host_scaffold_locus_id",
                "host_scaffold_count_unit", *CONTEXT_COLUMNS]
BRANCH_COLUMNS = ["host_scaffold_status", "host_scaffold_recipient_gene_count",
                  "host_scaffold_unresolved_taxon_gene_count",
                  "host_scaffold_mapped_gene_count", "host_scaffold_count", *CONTEXT_COLUMNS]


def species_key(value):
    return "" if value is None or pd.isna(value) else str(value).strip().replace(" ", "_")


def gff_host_taxid(path):
    """Read explicit source taxonomy, never infer it from sequence similarity."""
    if not path:
        return None
    ids = set()
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as stream:
        for line in stream:
            if line.startswith("##FASTA"):
                break
            if line.startswith("##species "):
                match = re.fullmatch(
                    r"##species https?://www\.ncbi\.nlm\.nih\.gov/Taxonomy/Browser/wwwtax\.cgi\?id=([1-9][0-9]*)\s*",
                    line,
                )
                if match:
                    ids.add(int(match[1]))
            elif not line.startswith("#"):
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) > 9 and not any(fields[9:]):
                    fields = fields[:9]
                if len(fields) == 9 and fields[2] == "region":
                    for attribute in fields[8].split(";"):
                        if attribute.startswith("Dbxref="):
                            for value in attribute[len("Dbxref="):].split(","):
                                if re.fullmatch(r"taxon:[1-9][0-9]*", value):
                                    ids.add(int(value.split(":")[1]))
    if len(ids) > 1:
        raise ValueError("Conflicting source taxids in GFF; supply --host-taxid")
    return next(iter(ids)) if ids else None


def resolve_host_taxid(explicit, gff, species, ncbi):
    if explicit is not None:
        if explicit <= 0:
            raise ValueError("Host taxid must be positive")
        return explicit
    annotated = gff_host_taxid(gff)
    if annotated is not None:
        return annotated
    name = species.replace("_", " ")
    ids = ncbi.get_name_translator([name]).get(name, [])
    # An explicit unidentified species label identifies only its genus. Retain
    # that resolution: lower ranks remain unresolved in RankResolver.
    unknown_species = re.fullmatch(r"([A-Z][a-z]+) sp\.? unknown", name)
    if unknown_species:
        genus = unknown_species[1]
        genus_ids = ncbi.get_name_translator([genus]).get(genus, [])
        if len(genus_ids) == 1 and ncbi.get_rank(genus_ids).get(genus_ids[0]) == "genus":
            return genus_ids[0]
    if len(ids) != 1:
        raise ValueError(f"Host name must resolve uniquely; supply --host-taxid: {name}")
    return ids[0]


def validate_gene_table(data):
    """Reject partial/corrupt rank rows instead of silently shrinking denominators."""
    required = set(GENE_TABLE_FIELDS)
    if not required.issubset(data.columns):
        raise ValueError("Invalid scaffold gene taxonomy schema")
    data["species"] = data.species.map(species_key)
    for field in required - {"host_taxid"}:
        values = data[field].drop_duplicates()
        if values.isna().any() or values.astype(str).str.strip().eq("").any():
            raise ValueError(f"Empty scaffold taxonomy field: {field}")
    if not set(data["rank"].unique()).issubset(RANKS):
        raise ValueError("Invalid scaffold taxonomy rank")
    if not set(data.label.unique()).issubset({"compatible", "incompatible", "unresolved"}):
        raise ValueError("Invalid scaffold taxonomy label")
    if not set(data.count_unit.unique()).issubset({"gff_locus", "cds_id"}):
        raise ValueError("Invalid scaffold taxonomy counting unit")
    if data.duplicated(["species", "gene_id", "rank"]).any():
        raise ValueError("Duplicate species/gene/rank scaffold taxonomy rows")
    groups = data.groupby(["species", "gene_id"], observed=True, sort=False)
    if groups.size().ne(len(RANKS)).any():
        raise ValueError("Incomplete ranks for scaffold taxonomy gene")
    if groups[["scaffold", "locus_id", "count_unit"]].nunique().gt(1).any().any():
        raise ValueError("Inconsistent gene identity across scaffold taxonomy ranks")
    hosts = data[["host_taxid", "label"]].drop_duplicates()
    host_ids = pd.to_numeric(hosts.host_taxid, errors="coerce")
    missing_host = hosts.host_taxid.isna() | hosts.host_taxid.astype(str).str.strip().eq("")
    if (~missing_host & (host_ids.isna() | host_ids.le(0) | host_ids.mod(1).ne(0))).any():
        raise ValueError("Invalid host taxid")
    if ((host_ids.isna() | host_ids.le(0)) & hosts.label.ne("unresolved")).any():
        raise ValueError("Resolved label without a host taxid")
    if data.groupby(["species", "rank"], observed=True, sort=False).host_taxid.nunique(dropna=False).gt(1).any():
        raise ValueError("Inconsistent host taxid within species/rank")
    loci = data.groupby(["species", "count_unit", "locus_id"], observed=True, sort=False)
    if loci.scaffold.nunique().gt(1).any():
        raise ValueError("Locus maps to multiple scaffolds")
    if data.groupby([loci.ngroup(), data["rank"]], observed=True, sort=False).label.nunique().gt(1).any():
        raise ValueError("Conflicting isoform labels in scaffold taxonomy input")


def composition(labels, count_units):
    counts = Counter(labels)
    total = sum(counts.values())
    compatible = counts["compatible"]
    incompatible = counts["incompatible"]
    classified = compatible + incompatible
    return dict(zip(METRICS, (total, compatible, incompatible, counts["unresolved"],
                             sum(unit == "cds_id" for unit in count_units),
                             classified / total if total else None,
                             compatible / classified if classified else None,
                             compatible / total if total else None), strict=True))


def gff_loci(path):
    """Exact GFF3 Parent / GTF gene_id relationships; no ID suffix heuristics."""
    parents, genes = {}, set()
    if not path:
        return {}
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as stream:
        for line in stream:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            # Some exporters append empty columns after the nine GFF fields.
            # They carry no annotation; never discard a populated extra field.
            if len(fields) > 9 and not any(fields[9:]):
                fields = fields[:9]
            if len(fields) != 9:
                raise ValueError("Malformed GFF record")
            attrs = {}
            for field in fields[8].split(";"):
                parts = field.strip().split("=", 1) if "=" in field else field.strip().split(None, 1)
                if len(parts) == 2:
                    attrs[parts[0]] = parts[1].strip().strip('"')
            identifier = unquote(attrs.get("ID", ""))
            gene = unquote(attrs.get("gene_id", ""))
            transcript = unquote(attrs.get("transcript_id", ""))
            if fields[2].lower() in {"gene", "pseudogene"} and identifier:
                genes.add(identifier)
            if gene:
                genes.add(gene)
                if transcript:
                    parents.setdefault(transcript, set()).add(gene)
            if identifier and attrs.get("Parent"):
                parents.setdefault(identifier, set()).update(unquote(x) for x in attrs["Parent"].split(","))

    # Store only a unique root (or None), never an arbitrarily large ambiguous
    # root set. Parent-only admission avoids caching one-use exon/CDS leaves;
    # the entry cap also bounds this extra memory on very large annotations.
    resolved = {}
    missing = object()
    max_cached_ancestors = 65536

    def ancestors(identifier, seen, cache_result=False):
        if identifier in seen:
            raise ValueError("Cycle in GFF Parent relationships")
        if identifier in genes:
            return {identifier}
        root = resolved.get(identifier, missing)
        if root is not missing:
            return {root} if root is not None else set()
        roots = set().union(*(ancestors(p, seen | {identifier}, True)
                              for p in parents.get(identifier, ())))
        # Always finish every Parent branch, even once multiple roots are found:
        # a later branch may contain a cycle that must still be rejected.
        if cache_result and len(roots) <= 1 and len(resolved) < max_cached_ancestors:
            resolved[identifier] = next(iter(roots), None)
        return roots

    result = {}
    for identifier in parents.keys() | genes:
        roots = ancestors(identifier, set())
        if len(roots) == 1:
            result[identifier] = next(iter(roots))
    return result


class RankResolver:
    def __init__(self, ncbi):
        self.ncbi = ncbi
        self._ranks = {}

    def ranks(self, taxid):
        if taxid not in self._ranks:
            self._ranks[taxid] = self._resolve_ranks(taxid)
        return self._ranks[taxid]

    def _resolve_ranks(self, taxid):
        if taxid <= 0:
            return {}
        try:
            lineage = self.ncbi.get_lineage(taxid)
        except ValueError:
            return {}
        ranks = self.ncbi.get_rank(lineage)
        result = {rank: tid for tid, rank in ranks.items()}
        if "domain" not in result and "superkingdom" in result:
            result["domain"] = result["superkingdom"]
        return result


def build_tables(gff_info, taxonomy, species, host_taxid, resolver, loci=None):
    """One row per input CDS identifier and rank; aggregates count loci once.

    Missing explicit locus ancestry uses the CDS identifier as its counting
    unit and is disclosed. Conflicting isoform labels make a locus unresolved.
    """
    loci = loci or {}
    required = {"gene_id", "chromosome"}
    if not required.issubset(gff_info.columns):
        raise ValueError("GFF info requires gene_id and chromosome")
    gff_info = gff_info.fillna("").drop_duplicates()
    if not species_key(species) or gff_info.gene_id.astype(str).str.strip().eq("").any():
        raise ValueError("Species and gene IDs must be nonempty")
    taxids = pd.to_numeric(taxonomy.lca_taxid, errors="raise")
    if (taxids.isna() | taxids.lt(0) | taxids.mod(1).ne(0)).any():
        raise ValueError("CDS taxonomy taxids must be nonnegative integers")
    if gff_info.gene_id.duplicated().any() or taxonomy.gene_id.duplicated().any():
        raise ValueError("Duplicate gene IDs in GFF info or CDS taxonomy")
    host = resolver.ranks(int(host_taxid))
    if not host:
        raise ValueError("Host taxid could not be resolved")
    assigned = dict(zip(taxonomy.gene_id, taxids.astype("int64"), strict=True))
    rows = []
    for row in gff_info.to_dict("records"):
        if not row["chromosome"] or row.get("splice_mode") == "trans-splicing":
            continue
        gene = str(row["gene_id"])
        locus = loci.get(str(row.get("gff_transcript_id", ""))) or loci.get(gene)
        rank_ids = resolver.ranks(int(assigned.get(gene, 0)))
        for rank in RANKS:
            h, t = host.get(rank), rank_ids.get(rank)
            label = "unresolved" if not h or not t else ("compatible" if h == t else "incompatible")
            rows.append(dict(species=species_key(species), gene_id=gene, scaffold=str(row["chromosome"]),
                             locus_id=locus or gene, count_unit="gff_locus" if locus else "cds_id",
                             rank=rank, host_taxid=h, label=label))
    genes = pd.DataFrame(rows, columns=GENE_TABLE_FIELDS)
    if genes.empty:
        return genes, pd.DataFrame(columns=["species", "scaffold", "rank", "host_taxid", *METRICS])
    # A locus on multiple scaffolds cannot be treated as single-scaffold evidence.
    if (genes.groupby(["count_unit", "locus_id"]).scaffold.nunique() > 1).any():
        raise ValueError("GFF locus maps to multiple scaffolds")
    conflicts = genes.groupby(["scaffold", "count_unit", "locus_id", "rank"]).label.transform("nunique").gt(1)
    genes.loc[conflicts, "label"] = "unresolved"
    summaries = []
    for (scaffold, rank), group in genes.groupby(["scaffold", "rank"], sort=True):
        loci_group = group.drop_duplicates(["count_unit", "locus_id"])
        summaries.append(dict(species=species_key(species), scaffold=scaffold, rank=rank,
                              host_taxid=host.get(rank), **composition(loci_group.label, loci_group.count_unit)))
    return genes, pd.DataFrame(summaries)


def recipient_species(tree_path):
    if not tree_path or not Path(tree_path).is_file():
        return {}
    if __package__:
        from .hgt_species_tree import read_species_tree
    else:
        from hgt_species_tree import read_species_tree
    tree = read_species_tree(tree_path)
    result = {}
    for node in tree.find_clades():
        label = node.name
        if label is None:
            continue
        key = species_key(label)
        if key in result:
            raise ValueError(f"Ambiguous species-tree label: {label}")
        result[key] = {species_key(tip.name) for tip in node.get_terminals()}
    return result


def _apply_context_rows(frame, rows, columns):
    """Assign whole columns while retaining dtype and ordered index updates."""
    if not frame.index.is_unique:
        if any(not pd.api.types.is_scalar(label) for label in frame.index):
            raise ValueError("Invalid call for scalar access (setting)!")
        # Scalar .at updates affect every row with the same index label. Merge
        # in input order so partial updates retain earlier values. Index lookup
        # keeps distinct missing labels (None, NaN, NA, NaT) separate, as .at does.
        codes = frame.index.unique().get_indexer(frame.index)
        merged = {}
        for code, row in zip(codes, rows, strict=True):
            merged.setdefault(code, {}).update(row)
        rows = [merged[code] for code in codes]
    for column in columns:
        frame[column] = pd.Series(
            [row.get(column, old) for row, old in zip(rows, frame[column], strict=True)],
            index=frame.index, dtype=frame[column].dtype,
        )


def attach_context(branches, genes, directory, tree_path):
    """Exclude the union of all candidate loci, across OGs, from background.

    Branch pools unique recipient scaffolds, counting each locus once. Gene
    rows retain all existing candidates and describe that gene's host scaffold.
    """
    branches = pd.concat([branches.drop(columns=BRANCH_COLUMNS, errors="ignore"),
                          pd.DataFrame(None, index=branches.index, columns=BRANCH_COLUMNS, dtype=object)], axis=1)
    genes = pd.concat([genes.drop(columns=GENE_COLUMNS, errors="ignore"),
                      pd.DataFrame(None, index=genes.index, columns=GENE_COLUMNS, dtype=object)], axis=1)
    for frame in (branches, genes):
        frame["host_scaffold_status"] = "missing_scaffold_taxonomy"
    files = sorted(Path(directory).glob("*_gene_taxonomy.tsv")) if directory else []
    if not files:
        return branches, genes
    gene_taxa = genes.gene_taxon.map(species_key)
    candidate_keys = {(taxon, str(gene_id)) for taxon, gene_id in zip(gene_taxa, genes.gene_id, strict=True)}
    candidate_ids = {gene_id for _, gene_id in candidate_keys}
    lookup, scaffold_metrics, seen_species = {}, {}, set()
    # Genome outputs are per species: never retain all species' full gene tables
    # together. Only candidate identities and candidate-scaffold totals survive.
    for path in files:
        # Categories retain literal TSV identifiers and share repeated values across ranks.
        data = pd.read_csv(path, sep="\t", dtype=dict.fromkeys(GENE_TABLE_FIELDS, "category"),
                           keep_default_na=False)
        validate_gene_table(data)
        species = set(data.species.unique())
        if species & seen_species:
            raise ValueError("Duplicate species in scaffold taxonomy files")
        seen_species.update(species)
        identities = data.loc[data.gene_id.isin(candidate_ids)].drop_duplicates(["species", "gene_id"])
        matched = {(r.species, r.gene_id): r for r in identities.itertuples()
                   if (r.species, r.gene_id) in candidate_keys}
        if not matched:
            continue
        lookup.update(matched)
        excluded = {(r.species, r.count_unit, r.locus_id) for r in matched.values()}
        target_scaffolds = {(r.species, r.scaffold) for r in matched.values()}
        target_rows = data.loc[data.scaffold.isin({scaffold for _, scaffold in target_scaffolds})]
        for key, group in target_rows.groupby(["species", "scaffold"], observed=True, sort=False):
            if key not in target_scaffolds:
                continue
            metrics = {}
            for rank in RANKS:
                ranked = group.loc[group["rank"].eq(rank)].drop_duplicates(["count_unit", "locus_id"])
                if ranked.empty:
                    raise ValueError(f"Missing rank {rank} for scaffold {key}")
                for background in (False, True):
                    selected = ranked.loc[[(key[0], r.count_unit, r.locus_id) not in excluded
                                           for r in ranked.itertuples()]] if background else ranked
                    prefix = f"host_scaffold_{'background_' if background else ''}{rank}_"
                    metrics.update({prefix + k: v for k, v in composition(selected.label, selected.count_unit).items()})
            scaffold_metrics[key] = metrics
    gene_contexts = []
    for taxon, gene_id in zip(gene_taxa, genes.gene_id, strict=True):
        record = lookup.get((taxon, str(gene_id)))
        if record is None:
            gene_contexts.append({"host_scaffold_status": "gene_not_mapped"})
            continue
        gene_contexts.append(ChainMap(
            {"host_scaffold_status": "measured", "host_scaffold_id": record.scaffold,
             "host_scaffold_locus_id": record.locus_id, "host_scaffold_count_unit": record.count_unit},
            scaffold_metrics[(record.species, record.scaffold)],
        ))
    _apply_context_rows(genes, gene_contexts, GENE_COLUMNS)
    recipients = recipient_species(tree_path)
    tree_species = set().union(*recipients.values())
    branch_genes = genes[["orthogroup", "gene_id"]].assign(gene_taxon=gene_taxa)
    gene_groups = {key: group for key, group in branch_genes.groupby("orthogroup")}
    empty_genes = branch_genes.iloc[:0]
    branch_contexts = []
    for transfer_value, orthogroup, candidate_genes in zip(
        branches.generax_transfer, branches.orthogroup, branches.candidate_genes, strict=True
    ):
        context = {}
        branch_contexts.append(context)
        transfer = str(transfer_value).split("@")
        taxa = recipients.get(species_key(transfer[2])) if len(transfer) == 3 and transfer[0] == "Y" else None
        if taxa is None:
            context["host_scaffold_status"] = "recipient_unresolved"
            continue
        group = gene_groups.get(orthogroup, empty_genes)
        ids = {g.strip() for g in str(candidate_genes).split(";")}
        candidates = group.loc[group.gene_id.isin(ids)]
        unknown_taxa = int((~candidates.gene_taxon.isin(tree_species)).sum())
        selected = candidates.loc[candidates.gene_taxon.isin(taxa)]
        mapped = []
        for taxon, gene_id in zip(selected.gene_taxon, selected.gene_id, strict=True):
            record = lookup.get((taxon, str(gene_id)))
            if record is not None:
                mapped.append(record)
        keys = {(r.species, r.scaffold) for r in mapped}
        context["host_scaffold_recipient_gene_count"] = len(selected)
        context["host_scaffold_unresolved_taxon_gene_count"] = unknown_taxa
        context["host_scaffold_mapped_gene_count"] = len(mapped)
        context["host_scaffold_count"] = len(keys)
        complete = len(mapped) == len(selected) and unknown_taxa == 0
        context["host_scaffold_status"] = ("measured" if complete else "partial") if keys else "no_recipient_scaffold"
        if not keys:
            continue
        for background in ("", "background_"):
            for rank in RANKS:
                prefix = f"host_scaffold_{background}{rank}_"
                # Pool counts over unique scaffolds, then recompute fractions.
                totals = {name: sum(scaffold_metrics[key][prefix + name] for key in keys) for name in METRICS[:5]}
                n, c, i = totals["total_count"], totals["compatible_count"], totals["incompatible_count"]
                totals.update(classified_fraction=(c + i) / n if n else None,
                              compatible_fraction=c / (c + i) if c + i else None,
                              compatible_all_fraction=c / n if n else None)
                for name, value in totals.items():
                    context[prefix + name] = value
    _apply_context_rows(branches, branch_contexts, BRANCH_COLUMNS)
    return branches, genes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gff-info", required=True)
    parser.add_argument("--gff", default="")
    parser.add_argument("--taxonomy", required=True)
    parser.add_argument("--species", required=True)
    parser.add_argument("--host-taxid", type=int)
    parser.add_argument("--taxonomy-dbfile", required=True)
    parser.add_argument("--gene-out", required=True)
    parser.add_argument("--scaffold-out", required=True)
    args = parser.parse_args()
    from ete4 import NCBITaxa
    if not Path(args.taxonomy_dbfile).is_file():
        raise FileNotFoundError(args.taxonomy_dbfile)
    ncbi = NCBITaxa(dbfile=args.taxonomy_dbfile)
    taxid = resolve_host_taxid(args.host_taxid, args.gff, args.species, ncbi)
    taxonomy = pd.read_csv(args.taxonomy, sep="\t", header=None, dtype=str, keep_default_na=False)
    if taxonomy.shape[1] != 9:
        raise ValueError("Expected 9-column MMseqs2 CDS taxonomy output")
    taxonomy = taxonomy.iloc[:, :2].set_axis(["gene_id", "lca_taxid"], axis=1)
    genes, scaffolds = build_tables(pd.read_csv(args.gff_info, sep="\t", dtype=str, keep_default_na=False),
                                    taxonomy, args.species, taxid, RankResolver(ncbi), gff_loci(args.gff))
    for frame, path in ((genes, args.gene_out), (scaffolds, args.scaffold_out)):
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        frame.to_csv(path, sep="\t", index=False)


if __name__ == "__main__":
    main()
