#!/usr/bin/env python3
"""Evaluate paired representative DNA CDS sets with one frozen BUSCO contract."""

from __future__ import annotations

import argparse
import copy
import csv
import fcntl
import gzip
import hashlib
import json
import re
import shutil
import subprocess
import tempfile
from collections import Counter
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from pathlib import Path

from busco_quality_metadata import parse_short_summary
from dated_tree_presentation import STATUS, STATUS_COLOURS, STATUS_LABELS
from filesystem_io import receipted_compressed_member
from gene_model_refinement import verified_input_rows
from input_generation_array_state import FreshDigestBatch, atomic_json, digest
from rescue_coding_paths import alignment_support
from rescue_model_store import frozen_model_store_key, iter_accepted_models
from rescue_oriongeno_admission import BASIS as ORIONGENO_WITHOUT_DONOR
from rescue_swissprot_evidence import COLOURS as SWISSPROT_COLOURS
from rescue_swissprot_evidence import GROUPS as SWISSPROT_GROUPS
from rescue_swissprot_evidence import LABELS as SWISSPROT_LABELS
from rescue_swissprot_evidence import collect as collect_rescue_swissprot_evidence
from species_labeling import extract_species_label

RESCUE_SUPPORT = ("nearest_only", "balanced_only", "both")
RESCUE_SUPPORT_COLOURS = ("#5275b5", "#9a6ab2", "#37956f")
RESCUE_SUPPORT_LABELS = ("Nearest relatives only", "Phylogenetically balanced only", "Both reference groups")
RESCUE_SELF_COLOUR = "#b59b5b"
RESCUE_SELF_LABEL = "Self-species only"
RESCUE_NO_DONOR_COLOUR = "#63a7a0"
RESCUE_NO_DONOR_LABEL = "OrionGeno without donor support"
PATH_SUPPORT = (*RESCUE_SUPPORT, "self_only", "other_interspecies")
PATH_SUPPORT_COLOURS = (*RESCUE_SUPPORT_COLOURS, RESCUE_SELF_COLOUR, "#8a929b")
PATH_SUPPORT_LABELS = (*RESCUE_SUPPORT_LABELS, RESCUE_SELF_LABEL, "Other interspecies only")
# Keep the legacy count fields above readable; the current view uses all three
# support types, including self support in a mixed donor set.
SUPPORT_GROUPS = ("self_only", "relative_only", "phylogenetic_only", "multiple")
SUPPORT_GROUP_COLOURS = (RESCUE_SELF_COLOUR, *RESCUE_SUPPORT_COLOURS)
SUPPORT_GROUP_LABELS = ("Self species only", "Nearest relatives only", "Phylogenetically balanced references only", "Multiple groups (at least two)")
PATH_SUPPORT_GROUPS = (*SUPPORT_GROUPS, "other_interspecies")
PATH_SUPPORT_GROUP_COLOURS = (*SUPPORT_GROUP_COLOURS, "#8a929b")
PATH_SUPPORT_GROUP_LABELS = (*SUPPORT_GROUP_LABELS, "Other interspecies only")
REPEAT_GROUPS = ("te_hit", "other_repeat_hit", "no_repeat_hit", "not_assessed")
REPEAT_GROUP_COLOURS = ("#b45158", "#d99843", "#477b80", "#d6dbe1")
REPEAT_GROUP_LABELS = ("TE overlap", "Other / unclassified repeat overlap", "Assessed: no repeat overlap", "Not assessed")


def repeat_group(record):
    """Classify CDS overlap without inferring whether a locus is a functional gene."""
    if record.get("status") == "not_provided":
        if any(record.get(key) is not None for key in ("masked_fraction", "te_annotated_fraction", "classes")):
            raise ValueError("Unavailable repeat evidence must have null measurements")
        return "not_assessed"
    masked, te = record.get("masked_fraction"), record.get("te_annotated_fraction")
    if (record.get("status") != "available" or type(masked) not in (int, float) or type(te) not in (int, float)
            or not 0 <= te <= masked <= 1 or not isinstance(record.get("classes"), list)
            or any(not isinstance(c, str) or not c for c in record["classes"])
            or bool(masked) != bool(record["classes"])):
        raise ValueError("Invalid repeat overlap measurements")
    return "te_hit" if te > 0 else "other_repeat_hit" if masked > 0 else "no_repeat_hit"


def collect_rescue_repeat_evidence(changes, evidence_dir=None):
    """Join immutable evidence audits to the exact rescued loci in Before."""
    from rescue_model_evidence import read_json_snapshot

    if evidence_dir is not None and not Path(evidence_dir).is_dir():
        raise ValueError("Rescue evidence directory does not exist")
    updates = {}
    snapshots = {}
    for name, value in changes["species"].items():
        if value["refinement_status"] == "not_analysed":
            updates[name] = (None, None)
            continue
        total = value["prior_rescued_loci"]
        counts = dict.fromkeys(REPEAT_GROUPS, 0)
        counts["not_assessed"] = total
        directory = Path(evidence_dir) / name if evidence_dir is not None else None
        if directory is None or not directory.exists():
            updates[name] = (counts, None)
            continue
        source = changes.get("evidence", {}).get(name, {})
        loci = source.get("rescued_loci_support")
        if not isinstance(loci, dict) or len(loci) != total:
            raise ValueError("Repeat audit needs complete rescued-locus identities: " + name)
        receipt, receipt_hash = read_json_snapshot(directory / "receipt.json")
        records, records_hash = read_json_snapshot(directory / "evidence.json")
        key = receipt.get("key", {})
        inputs = key.get("inputs", {})
        selection = changes.get("rescue_reference_selection", {})
        model_members = source.get("rescue_model_members_sha256")
        if model_members is None:
            model_members = {"models.json": source.get("rescue_models_sha256")}
        if not isinstance(model_members, dict) or not model_members:
            raise ValueError("Repeat audit needs frozen rescue-model members: " + name)
        if any(not isinstance(member, str) or not member or "\\" in member
               or Path(member).is_absolute() or ".." in Path(member).parts
               for member in model_members):
            raise ValueError("Repeat audit has unsafe rescue-model members: " + name)
        expected = {f"/rescued/{name}/{member}": sha for member, sha in model_members.items()}
        expected[f"/rescued/{name}/receipt.json"] = source.get("rescue_receipt_sha256")
        if (key.get("schema") != 1 or key.get("species") != name or not isinstance(inputs, dict)
                or receipt.get("files", {}).get("evidence.json") != records_hash
                or any(wanted is None or [h for p, h in inputs.items() if p.endswith(suffix)] != [wanted]
                       for suffix, wanted in expected.items())
                or selection.get("plan_sha256") not in [h for p, h in inputs.items() if p.endswith("/plan.json")]):
            raise ValueError("Repeat audit belongs to different rescue models: " + name)
        snapshots[str(directory / "receipt.json")] = receipt_hash
        snapshots[str(directory / "evidence.json")] = records_hash
        by_id = {}
        if not isinstance(records, list):
            raise ValueError("Repeat audit records must be a list")
        for record in records:
            identifier = record["model_id"]
            if identifier in by_id or record.get("rescue_status") != "accepted":
                raise ValueError("Duplicate or unaccepted repeat audit model: " + identifier)
            by_id[identifier] = record
        if set(by_id) != {r["source_model_id"] for r in loci.values()}:
            raise ValueError("Repeat audit model membership differs from rescued loci: " + name)
        counts = dict.fromkeys(REPEAT_GROUPS, 0)
        per_locus = {}
        for gene, model in loci.items():
            record = by_id[model["source_model_id"]]["repeat"]
            category = repeat_group(record)
            counts[category] += 1
            per_locus[gene] = {"source_model_id": model["source_model_id"], "category": category, **record}
        updates[name] = (counts, {"audit_receipt_sha256": receipt_hash, "audit_records_sha256": records_hash,
                                 "audit_directory": str(directory.resolve()), "loci": per_locus})
    boundary = FreshDigestBatch()
    if boundary.read(snapshots) != snapshots:
        raise ValueError("Repeat audit changed while loading")
    boundary.check()
    for name, (counts, evidence) in updates.items():
        changes["species"][name]["rescue_repeat_groups"] = counts
        if evidence is not None:
            changes.setdefault("evidence", {}).setdefault(name, {})["rescued_loci_repeat"] = evidence
        else:
            changes.get("evidence", {}).get(name, {}).pop("rescued_loci_repeat", None)
    changes["repeat_group_classification"] = (
        "CDS overlap with the supplied repeat annotation: any TE-labelled overlap takes priority; otherwise any "
        "other/unclassified repeat overlap; assessed no overlap; or not assessed. Each rescued locus counts once. "
        "Overlap does not establish TE origin or lack of gene function; no overlap does not establish a true gene."
    )
    return changes


def group_support_evidence(evidence, species, selection, *, allow_other=False):
    """Count each locus/path once by S/R/P membership, not donor-species count."""
    nearest = set(selection["nearest_references"][species]) - {species}
    balanced = set(selection["common_references"]) - {species}
    groups = PATH_SUPPORT_GROUPS if allow_other else SUPPORT_GROUPS
    counts = dict.fromkeys(groups, 0)
    for identifier, record in evidence.items():
        donors = record.get("supporting_donors")
        if not allow_other and donors == [] and record.get("category") == ORIONGENO_WITHOUT_DONOR:
            counts[ORIONGENO_WITHOUT_DONOR] = counts.get(ORIONGENO_WITHOUT_DONOR, 0) + 1
            continue
        if (not isinstance(donors, list) or not donors
                or any(not isinstance(d, str) or not d for d in donors)):
            raise ValueError("Missing supporting donor evidence: " + identifier)
        donors = set(donors)
        if not allow_other and donors - nearest - balanced - {species}:
            raise ValueError("Rescue donor differs from the frozen reference selection: " + identifier)
        flags = (species in donors, bool(donors & nearest), bool(donors & balanced))
        number = sum(flags)
        category = "multiple" if number >= 2 else SUPPORT_GROUPS[flags.index(True)] if number else "other_interspecies"
        if category not in counts:
            raise ValueError("Rescue lacks S/R/P supporting donors: " + identifier)
        counts[category] += 1
    return counts


def regroup_model_support(changes):
    """Add the S/R/P view from per-model evidence without changing legacy fields."""
    selection = changes.get("rescue_reference_selection")
    if selection is None:
        return changes
    updates = {}
    for species, value in changes["species"].items():
        updates[species] = {}
        if value["refinement_status"] == "not_analysed":
            if any(value.get(k) is not None for k in ("rescue_support_groups", "accepted_path_support_groups")):
                raise ValueError("Unanalysed support groups must be unavailable")
            continue
        for legacy, output, evidence_key, total in (
            ("rescue_support_counts", "rescue_support_groups", "rescued_loci_support", value["prior_rescued_loci"]),
            ("accepted_path_support_counts", "accepted_path_support_groups", "accepted_paths_support",
             value["accepted_repair_paths"] + value["accepted_isoform_paths"]),
        ):
            if value.get(legacy) is None:
                if value.get(output) is not None:
                    raise ValueError("Support groups lack their source counts: " + species)
                continue
            evidence = changes.get("evidence", {}).get(species, {}).get(evidence_key)
            if not isinstance(evidence, dict) or len(evidence) != total:
                raise ValueError("Support regrouping needs complete per-model evidence: " + species)
            counts = group_support_evidence(evidence, species, selection, allow_other=legacy == "accepted_path_support_counts")
            if value.get(output) is not None and value[output] != counts:
                raise ValueError("Support groups disagree with per-model evidence: " + species)
            updates[species][output] = counts
    for species, value in updates.items():
        changes["species"][species].update(value)
    changes["support_group_classification"] = (
        "Donor groups are self species, nearest relatives and phylogenetically balanced references. "
        "Only means exactly one of these groups; multiple means at least two groups, not two donor species. "
        "A donor in both frozen reference lists supplies both reference groups. Other interspecies only means support outside these three groups; "
        "additional unselected donors remain in per-model evidence. Target RNA is separate from self-species homology."
    )
    return changes


def classify_accepted_path_support(models, species, selection, allowed_species):
    """Partition accepted paths by recorded homology donors, keeping RNA separate."""
    nearest = set(selection["nearest_references"][species]) - {species}
    balanced = set(selection["common_references"]) - {species}
    counts, evidence = dict.fromkeys(PATH_SUPPORT, 0), {}
    for model in models:
        if model.get("status") != "accepted":
            continue
        candidate = model["candidate"]
        identifier = candidate["candidate_id"]
        donors = model.get("donors")
        if (not isinstance(donors, list) or not donors
                or any(not isinstance(d, str) or d not in allowed_species for d in donors)):
            raise ValueError("Accepted coding path lacks valid supporting donors: " + identifier)
        donors = set(donors)
        # Target species is bound by the prediction receipt, not a candidate field.
        if (candidate["source_transcript_id"] != identifier or identifier in evidence
                or model["change_type"] not in {"model_revision", "isoform_addition"}
                or donors != set(candidate["support"]["donors"])
                or donors != {a["donor_species"] for a in model["alignments"] if a.get("supports_path", True)}):
            raise ValueError("Accepted coding-path identity/support records disagree: " + identifier)
        near, common = bool(donors & nearest), bool(donors & balanced)
        category = ("both" if near and common else "nearest_only" if near else "balanced_only" if common
                    else "self_only" if donors == {species} else "other_interspecies")
        counts[category] += 1
        evidence[identifier] = {"gene_id": model["gene_id"], "change_type": model["change_type"],
                                "supporting_donors": sorted(donors), "category": category,
                                "other_supporting_donors": sorted(donors - nearest - balanced - {species})}
    return counts, evidence


def genomic_targets(request):
    return set(request.get("target_species", request["sources"])) & request["sources"].keys()


def collect_accepted_path_support(root, changes):
    """Extend a saved model summary from verified predictions without rereading rescue models."""
    from plot_gene_model_refinement import verified_json

    plan_hash = digest(root / "plan.json")
    request = json.loads((root / "plan.json").read_text())["request"]
    if (changes["plan_sha256"] != plan_hash
            or changes["effective_receipt_sha256"] != digest(root / "effective/receipt.json")
            or {s for s, c in changes["species"].items() if c["refinement_status"] == "analysed"}
            != genomic_targets(request)):
        raise ValueError("Saved model counts belong to another refinement publication")
    selection = changes["rescue_reference_selection"]
    updates = {}
    for species, value in changes["species"].items():
        if value["refinement_status"] == "not_analysed":
            continue
        directory = root / "predictions" / species
        receipt_hash = digest(directory / "receipt.json")
        if receipt_hash != changes["evidence"][species]["prediction_receipt_sha256"]:
            raise ValueError("Saved prediction receipt changed: " + species)
        models = verified_json(directory, "predictions.json", plan_hash)
        counts, evidence = classify_accepted_path_support(models, species, selection, set(request["sources"]))
        for key, kind in (("accepted_repair_paths", "model_revision"), ("accepted_isoform_paths", "isoform_addition")):
            if value[key] != sum(e["change_type"] == kind for e in evidence.values()):
                raise ValueError("Saved accepted coding-path counts changed: " + species)
        if digest(directory / "receipt.json") != receipt_hash:
            raise ValueError("Prediction receipt changed while reading support: " + species)
        updates[species] = (counts, evidence)
    if digest(root / "plan.json") != plan_hash:
        raise ValueError("Refinement plan changed while collecting path support")
    for species, (counts, evidence) in updates.items():
        changes["species"][species]["accepted_path_support_counts"] = counts
        changes["evidence"][species]["accepted_paths_support"] = evidence
    return regroup_model_support(changes)


def classify_rescue_support(models, species, rescued, plan, *, method_intersections=None):
    """Count each accepted gene once using all consolidated supporting donors."""
    nearest = set(plan["nearest_references"][species]) - {species}
    balanced = set(plan["common_references"]) - {species}
    allowed = set(plan["donors"][species])
    if allowed != nearest | balanced:
        raise ValueError("Rescue donor groups differ from the frozen donor selection")
    counts = dict.fromkeys(RESCUE_SUPPORT, 0)
    evidence = {}
    aliases = {}
    for gene in rescued:
        for identifier in rescued[gene] if isinstance(rescued, dict) else [gene]:
            if identifier in aliases and aliases[identifier] != gene:
                raise ValueError("Rescue model maps to multiple source genes: " + identifier)
            aliases[identifier] = gene
    self_comparisons = {job["id"] for job in plan.get("synteny_jobs", [])
                        if job["a"] == job["b"] == species and job.get("kind") == "self"}
    for model in models:
        if model.get("status") != "accepted":
            continue
        identifier = model["model_id"]
        gene = aliases.get(identifier)
        if gene is None:
            raise ValueError("Accepted rescue gene IDs differ from the source annotation: " + species)
        if gene in evidence:
            raise ValueError("Duplicate accepted rescue gene: " + identifier)
        donors = set()
        methods = set()
        paths = model.get("alternative_coding_paths", [])
        if not isinstance(paths, list):
            raise ValueError("Malformed rescued alternative coding paths")
        path_support = {}
        for path in [model, *paths]:
            path_id = path.get("model_id")
            support = path.get("support")
            if not isinstance(support, list) or not support:
                raise ValueError("Accepted rescue gene lacks supporting donors: " + identifier)
            if not isinstance(path_id, str) or not path_id or path_id in path_support or path.get("problems"):
                raise ValueError("Invalid or duplicate rescued coding path: " + identifier)
            path_donors = set()
            for entry in support:
                donor = entry.get("donor")
                if (donor is None and len(support) == 1 and path is model
                        and plan.get("request", {}).get(ORIONGENO_WITHOUT_DONOR)
                        and model.get("search") == ORIONGENO_WITHOUT_DONOR
                        and entry.get("admission_basis") == ORIONGENO_WITHOUT_DONOR
                        and entry.get("target") == species and entry.get("oriongeno")):
                    methods.add("oriongeno")
                    continue
                retained_self = (
                    donor == species and entry.get("comparison") is None
                    and entry.get("retained_annotation_candidate") is True
                    and entry.get("genome_only") is True and path.get("retained_coding_path")
                    and isinstance(entry.get("alignment"), dict)
                    and bool(alignment_support({"support": [entry]}))
                )
                if (entry.get("target") != species or
                        (donor not in allowed and not (donor == species and (
                            entry.get("comparison") in self_comparisons or retained_self)))):
                    raise ValueError("Rescue support donor/target differs from the frozen plan")
                path_donors.add(donor)
                if method_intersections is not None:
                    methods.add("retained_annotation" if retained_self else
                                "annevo" if entry.get("annevo") else
                                "oriongeno" if entry.get("oriongeno") else
                                "synteny_based" if entry.get("comparison") else "miniprot")
            path_support[path_id] = sorted(path_donors)
            donors.update(path_donors)
        if method_intersections is not None:
            method_intersections["+".join(sorted(methods))] += 1
        near, common = bool(donors & nearest), bool(donors & balanced)
        category = ("both" if near and common else "nearest_only" if near else "balanced_only" if common
                    else "self_only" if donors else ORIONGENO_WITHOUT_DONOR)
        if category in counts:
            counts[category] += 1
        evidence[gene] = {"source_model_id": identifier, "supporting_donors": sorted(donors), "category": category,
                          "coding_path_support": path_support}
    if set(evidence) != set(rescued):
        raise ValueError("Accepted rescue gene IDs differ from the source annotation: " + species)
    return counts, evidence


def input_pairs(root, cds_dir=None, *, three_stage=False, rescue_output=None):
    """Native sources are frozen; extra CDS-only species are explicit passthroughs."""
    plan = json.loads((root / "plan.json").read_text())
    request = plan["request"]
    transcriptome_species = request.get("transcriptome_sources", {})
    targets = genomic_targets(request)
    effective = {r["species"]: r for r in verified_input_rows(root / "effective" / "inputs.tsv", ("cds",))}
    if set(effective) != targets:
        raise ValueError("Refinement species membership differs from the frozen plan")
    pairs = {}
    for name in sorted(targets):
        before = Path(request["sources"][name]["fasta"])
        if digest(before) != request["files"][str(before)]:
            raise ValueError("Refinement source CDS changed: " + str(before))
        pairs[name] = {"species": name, "before": str(before), "after": effective[name]["cds"],
                       "refinement_status": "analysed", "reason": ""}
    seen = set()
    if cds_dir and "target_species" not in request:
        for path in sorted(cds_dir.iterdir()):
            if path.name.startswith(".") or not path.is_file() or not re.search(r"\.(fa|fasta|fna)(\.gz)?$", path.name):
                continue
            name = extract_species_label(path.name, strip_extension=True)
            if not name:
                raise ValueError("Cannot identify CDS species: " + path.name)
            if name in seen:
                raise ValueError("Ambiguous CDS files for species: " + name)
            seen.add(name)
            if name not in pairs and name not in transcriptome_species:
                pairs[name] = {"species": name, "before": str(path.resolve()), "after": str(path.resolve()),
                               "refinement_status": "not_analysed",
                               "reason": "No matching genome/GFF in the refinement plan; CDS retained unchanged"}
    if three_stage:
        changes = collect_model_changes(root, list(pairs.values()), rescue_output)
        add_pre_rescue_pairs(list(pairs.values()), changes)
    return [pairs[n] for n in sorted(pairs)]


def add_pre_rescue_pairs(pairs, changes):
    selection = changes.get("rescue_reference_selection")
    if not selection:
        raise ValueError("Three-stage BUSCO needs the completed missing-gene rescue publication")
    anchor = Path(selection["rescue_output"]).resolve()
    if (digest(anchor / "plan.json") != selection["plan_sha256"]
            or digest(anchor / "augmented/receipt.json") != selection["augmented_receipt_sha256"]):
        raise ValueError("Frozen rescue metadata changed")
    rescue_plan = json.loads((anchor / "plan.json").read_text())
    for pair in pairs:
        name = pair["species"]
        if pair["refinement_status"] == "not_analysed":
            pair["pre_rescue"] = pair["before"]
            continue
        source = rescue_plan["request"]["sources"][name]["fasta"]
        if digest(source) != rescue_plan["request"]["files"][source]:
            raise ValueError("Pre-rescue CDS differs from the frozen rescue plan: " + name)
        pair["pre_rescue"] = source
    return pairs


def phases(pair):
    return ("pre_rescue", "before", "after") if "pre_rescue" in pair else ("before", "after")


PROTEIN_TRANSLATION_POLICY = {
    "schema": 1, "frame": 0, "terminal_stop": "remove_one",
    "partial_terminal_codon": "reject", "internal_stop": "reject",
    "invalid_base": "reject", "ambiguous_codon": "IUPAC_translation_or_X",
    "partial_start_or_stop": "retain_without_inventing_residues",
    "identifier": "preserve_first_header_token", "duplicate_identifier": "reject",
    "context_dependent_genetic_code": "reject",
}


def protein_genetic_code(value):
    from Bio.Data import CodonTable

    if type(value) is not int or value not in CodonTable.unambiguous_dna_by_id:
        raise ValueError("Unsupported protein translation genetic code: " + str(value))
    table = CodonTable.unambiguous_dna_by_id[value]
    if set(table.stop_codons) & table.forward_table.keys():
        raise ValueError("Context-dependent genetic code cannot be inferred from CDS alone: " + str(value))
    return table


def read_genetic_codes(pairs, root, path=None):
    """Use frozen native codes and explicit prepared codes for CDS-only species."""
    plan_path = root / "plan.json"
    plan_hash = digest(plan_path)
    native = json.loads(plan_path.read_text())["request"]["sources"]
    codes = {pair["species"]: native[pair["species"]]["genetic_code"]
             for pair in pairs if pair["species"] in native}
    if path is not None:
        path = Path(path)
        before = digest(path)
        with path.open(newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            fields = reader.fieldnames or []
            species_field = "species" if "species" in fields else "species_prefix"
            code_field = "genetic_code" if "genetic_code" in fields else "nuclear_genetic_code_id"
            if species_field not in fields or code_field not in fields:
                raise ValueError("Genetic-code TSV needs species/genetic_code or species_prefix/nuclear_genetic_code_id")
            seen = set()
            wanted = {pair["species"] for pair in pairs}
            for row in reader:
                name = row[species_field]
                if not name or name in seen:
                    raise ValueError("Missing/duplicate species in genetic-code TSV")
                seen.add(name)
                if name not in wanted:
                    continue
                raw = row[code_field]
                if not raw or not re.fullmatch(r"[1-9][0-9]*", raw):
                    raise ValueError("Missing/invalid genetic code: " + name)
                code = int(raw)
                protein_genetic_code(code)
                if name in codes and codes[name] != code:
                    raise ValueError("Genetic code differs from the frozen refinement plan: " + name)
                codes[name] = code
        if digest(path) != before:
            raise OSError("Genetic-code TSV changed while loading")
    if digest(plan_path) != plan_hash:
        raise OSError("Refinement plan changed while loading genetic codes")
    missing = sorted({pair["species"] for pair in pairs} - codes.keys())
    if missing:
        raise ValueError("Protein mode requires explicit genetic codes for CDS-only species: " + ", ".join(missing))
    for code in codes.values():
        protein_genetic_code(code)
    return codes


def translate_cds(source, destination, genetic_code, source_hash=None):
    """Audit declared-frame CDS; any rejected record prevents BUSCO admission."""
    from Bio.Seq import Seq
    from fasta_sequence_store import fasta_records

    table = protein_genetic_code(genetic_code)
    source_hash = source_hash or digest(source)
    counts, invalid, seen = Counter(), [], set()
    with destination.open("w", encoding="ascii", newline="\n") as output:
        for identifier, _header, sequence in fasta_records(Path(source)):
            counts["records"] += 1
            sequence = sequence.upper()
            reasons = []
            if identifier in seen:
                reasons.append("duplicate_identifier")
            seen.add(identifier)
            if not sequence:
                reasons.append("empty_sequence")
            if len(sequence) % 3:
                reasons.append("partial_terminal_codon")
            if set(sequence) - set("ACGTRYSWKMBDHVN"):
                reasons.append("invalid_base")
            peptide = (str(Seq(sequence[:len(sequence) // 3 * 3]).translate(table=genetic_code))
                       if len(sequence) >= 3 and "invalid_base" not in reasons else "")
            if "*" in peptide.removesuffix("*"):
                reasons.append("internal_stop")
            if not peptide.removesuffix("*"):
                reasons.append("empty_protein")
            counts["without_start_codon"] += sequence[:3] not in table.start_codons
            counts["without_terminal_stop"] += len(sequence) % 3 != 0 or sequence[-3:] not in table.stop_codons
            counts["ambiguous_sequence"] += bool(set(sequence) - set("ACGT"))
            if reasons:
                invalid.append({"identifier": identifier, "reasons": reasons})
                counts.update(reasons)
                continue
            counts["translated"] += 1
            counts["terminal_stop_removed"] += peptide.endswith("*")
            output.write(">" + identifier + "\n" + peptide.removesuffix("*") + "\n")
    if digest(source) != source_hash:
        raise OSError("CDS changed during protein translation")
    return {"schema": 1, "policy": PROTEIN_TRANSLATION_POLICY, "genetic_code": genetic_code,
            "source_sha256": source_hash, "protein_sha256": digest(destination),
            "counts": dict(counts), "invalid_records": invalid,
            "status": "rejected" if invalid or not counts["records"] else "translated"}


def _validate_admitted_input(descriptor, source_hash, genetic_code, *, species=None, phase=None):
    """Bind existing admission output to its DNA collection and audit."""
    from fasta_sequence_store import fasta_records
    from refinement_busco_inputs import ADMITTED_PROTEIN_POLICY

    fields = {"protein_path", "audit_path", "protein_sha256", "audit_sha256", "source_sha256", "policy"}
    if (not isinstance(descriptor, dict) or set(descriptor) != fields
            or descriptor["source_sha256"] != source_hash or descriptor["policy"] != ADMITTED_PROTEIN_POLICY):
        raise ValueError("Admitted protein input identity differs from its DNA collection")
    protein, audit_path = Path(descriptor["protein_path"]), Path(descriptor["audit_path"])
    if digest(protein) != descriptor["protein_sha256"] or digest(audit_path) != descriptor["audit_sha256"]:
        raise ValueError("Admitted protein input/audit changed")
    audit = json.loads(audit_path.read_text())
    counts = audit.get("counts", {})
    excluded = audit.get("excluded_records")
    if (audit.get("schema") != 1 or audit.get("status") != "translated"
            or (species is not None and audit.get("species") != species)
            or (phase is not None and audit.get("phase") != phase)
            or audit.get("policy") != ADMITTED_PROTEIN_POLICY or audit.get("genetic_code") != genetic_code
            or audit.get("source_sha256") != source_hash or audit.get("protein_sha256") != descriptor["protein_sha256"]
            or not isinstance(excluded, list)
            or any(type(counts.get(k)) is not int or counts[k] < 0 for k in ("records", "included", "excluded"))
            or counts["included"] < 1 or counts["records"] != counts["included"] + counts["excluded"]
            or counts["excluded"] != len(excluded)
            or any(not isinstance(row, dict) or not row.get("source_fasta_id") or not row.get("reason") for row in excluded)):
        raise ValueError("Admitted protein audit differs from its contracted input")
    seen = set()
    for identifier, _header, sequence in fasta_records(protein):
        if (identifier in seen or not sequence or set(sequence) - set("ACDEFGHIKLMNPQRSTVWYBXZJUO")):
            raise ValueError("Malformed admitted protein collection")
        seen.add(identifier)
    if len(seen) != counts["included"]:
        raise ValueError("Admitted protein count differs from its audit")
    if digest(audit_path) != descriptor["audit_sha256"] or digest(protein) != descriptor["protein_sha256"]:
        raise OSError("Admitted protein input/audit changed during verification")
    return audit


def protein_input_identity(pair, phase, contract, source_hash):
    """Use one leaf identity for scheduling, execution and verified reuse."""
    key = {"contract": contract, "source_sha256": source_hash}
    admitted = contract.get("translation", {}).get("input_kind") == "admitted"
    if admitted:
        from refinement_busco_inputs import ADMITTED_PROTEIN_POLICY
        if contract.get("mode") != "proteins" or contract["translation"].get("policy") != ADMITTED_PROTEIN_POLICY:
            raise ValueError("Admitted inputs require an admitted protein contract")
        descriptor = pair.get("protein_inputs", {}).get(phase)
        if descriptor is None:
            raise ValueError("Missing admitted protein input: " + pair["species"] + "/" + phase)
        key["protein_input"] = descriptor
    elif pair.get("protein_inputs") is not None:
        raise ValueError("Admitted inputs require an admitted protein contract")
    return key


def verify_translation(directory, receipt):
    for filename, key in (("protein.faa", "protein_sha256"), ("translation_audit.json", "translation_audit_sha256")):
        path = directory / filename
        if not path.is_file() or digest(path) != receipt.get(key):
            raise ValueError("BUSCO translated input/audit changed; use a new report directory")
    audit = json.loads((directory / "translation_audit.json").read_text())
    code = receipt["key"]["contract"]["translation"]["genetic_codes"][directory.parent.name]
    if receipt["key"]["contract"]["translation"].get("input_kind") == "admitted":
        descriptor = receipt["key"].get("protein_input")
        original = _validate_admitted_input(descriptor, receipt["key"]["source_sha256"], code,
                                             species=directory.parent.name, phase=directory.name)
        if (audit != original or receipt["protein_sha256"] != descriptor["protein_sha256"]
                or receipt["translation_audit_sha256"] != descriptor["audit_sha256"]):
            raise ValueError("Retained admitted protein/audit differs from its contracted input")
        return
    if (audit.get("status") != "translated" or audit.get("invalid_records")
            or audit.get("policy") != PROTEIN_TRANSLATION_POLICY or audit.get("genetic_code") != code
            or audit.get("source_sha256") != receipt["key"]["source_sha256"]
            or audit.get("protein_sha256") != receipt["protein_sha256"]):
        raise ValueError("BUSCO translation audit differs from its contracted input")


def contracted_result(path, contract):
    result = read_result(path)
    if contract.get("mode") == "proteins" and result["mode"] != "proteins":
        raise ValueError("BUSCO summary does not match the requested protein mode")
    return result


def read_result(path):
    text = path.read_text()
    row = parse_short_summary(text, path)
    fields = {
        "complete": r"Complete BUSCOs \(C\)", "single": r"Complete and single-copy BUSCOs \(S\)",
        "duplicated": r"Complete and duplicated BUSCOs \(D\)", "fragmented": r"Fragmented BUSCOs \(F\)",
        "missing": r"Missing BUSCOs \(M\)", "total": r"Total BUSCO groups searched",
    }
    for name, label in fields.items():
        hits = re.findall(r"^\s*(\d+)\s+" + label, text, re.M)
        if len(hits) != 1:
            raise ValueError("Missing/ambiguous BUSCO count: " + name)
        row[name] = int(hits[0])
    if (row["total"] <= 0 or row["complete"] != row["single"] + row["duplicated"]
            or row["complete"] + row["fragmented"] + row["missing"] != row["total"]):
        raise ValueError("Inconsistent BUSCO counts")
    match = re.search(r"Creation date:\s*([^,)]+)", text)
    row["lineage_creation_date"] = match.group(1).strip() if match else ""
    row["dependencies"] = dict(re.findall(r"^\s*(hmmsearch|metaeuk):\s*(\S+)", text, re.M))
    for key in ("lineage", "mode", "busco_version", "lineage_creation_date"):
        if not row[key]:
            raise ValueError("Missing BUSCO comparability metadata: " + key)
    return row


def paired_result(pair, before, after):
    keys = ("lineage", "lineage_creation_date", "total", "mode", "busco_version", "dependencies")
    if any(before[k] != after[k] for k in keys):
        raise ValueError("Noncomparable BUSCO pair: " + pair["species"])
    return dict(pair, before_result=before, after_result=after,
                delta_complete=after["complete"] - before["complete"],
                delta_complete_pp=100 * (after["complete"] - before["complete"]) / before["total"],
                delta_duplicated=after["duplicated"] - before["duplicated"])


def staged_result(pair, before, after, pre_rescue=None):
    row = paired_result(pair, before, after)
    if pre_rescue is not None:
        rescue = paired_result(pair, pre_rescue, before)
        row.update(pre_rescue_result=pre_rescue,
                   delta_rescue_complete=rescue["delta_complete"],
                   delta_rescue_complete_pp=rescue["delta_complete_pp"],
                   delta_total_complete=after["complete"] - pre_rescue["complete"])
    return row


def _run_one(pair, phase, report, contract, cpus):
    source = Path(pair[phase])
    source_hash = digest(source)
    key = protein_input_identity(pair, phase, contract, source_hash)
    directory = report / "runs" / pair["species"] / phase
    directory.mkdir(parents=True, exist_ok=True)
    summary, receipt = directory / "summary.txt", directory / "receipt.json"
    full_table = directory / "full_table.tsv"
    protein_mode = contract.get("mode", "transcriptome") == "proteins"
    with (directory / ".lock").open("w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if receipt.exists():
            saved = json.loads(receipt.read_text())
            if (saved["key"] != key or digest(summary) != saved["summary_sha256"]
                    or not full_table.is_file() or digest(full_table) != saved.get("full_table_sha256")):
                raise ValueError("BUSCO cache changed; use a new report directory")
            if protein_mode:
                verify_translation(directory, saved)
            return contracted_result(summary, contract)
        # Reuse only exact bytes under the same complete BUSCO contract.
        previous = report / "runs" / pair["species"] / ("pre_rescue" if phase == "before" and "pre_rescue" in pair else "before")
        if phase != phases(pair)[0] and (previous / "receipt.json").exists():
            saved = json.loads((previous / "receipt.json").read_text())
            if (saved["key"] == key and digest(previous / "summary.txt") == saved["summary_sha256"]
                    and (previous / "full_table.tsv").is_file()
                    and digest(previous / "full_table.tsv") == saved.get("full_table_sha256")):
                translation = {}
                if protein_mode:
                    verify_translation(previous, saved)
                    for filename in ("protein.faa", "translation_audit.json"):
                        shutil.copyfile(previous / filename, directory / filename)
                    translation = {key: digest(directory / filename) for filename, key in
                                   (("protein.faa", "protein_sha256"), ("translation_audit.json", "translation_audit_sha256"))}
                shutil.copyfile(previous / "summary.txt", summary)
                shutil.copyfile(previous / "full_table.tsv", full_table)
                atomic_json(receipt, {"key": key, "summary_sha256": digest(summary),
                                      "full_table_sha256": digest(full_table), "reused_identical_before": True,
                                      **translation})
                return contracted_result(summary, contract)
        # Preserve small QC tables and logs; discard large temporary predictor files.
        with tempfile.TemporaryDirectory(prefix="gg-refinement-busco-") as scratch:
            scratch = Path(scratch)
            translation = {}
            busco_input = scratch / "input.fasta"
            if protein_mode:
                code = contract["translation"]["genetic_codes"][pair["species"]]
                if "protein_input" in key:
                    descriptor = key["protein_input"]
                    audit = _validate_admitted_input(descriptor, source_hash, code,
                                                     species=pair["species"], phase=phase)
                    shutil.copyfile(descriptor["protein_path"], scratch / "input.fasta")
                    if digest(scratch / "input.fasta") != descriptor["protein_sha256"]:
                        raise OSError("Admitted protein input changed during copying")
                else:
                    audit = translate_cds(source, scratch / "input.fasta", code, source_hash)
                if "protein_input" in key:
                    shutil.copyfile(descriptor["audit_path"], directory / "translation_audit.json")
                    if digest(directory / "translation_audit.json") != descriptor["audit_sha256"]:
                        raise OSError("Admitted protein audit changed during copying")
                else:
                    atomic_json(directory / "translation_audit.json", audit)
                if audit["status"] != "translated":
                    raise ValueError("Protein translation rejected CDS; inspect translation_audit.json: " + pair["species"] + "/" + phase)
                shutil.copyfile(scratch / "input.fasta", directory / "protein.faa")
                translation = {"protein_sha256": digest(directory / "protein.faa"),
                               "translation_audit_sha256": digest(directory / "translation_audit.json")}
            elif source.suffix == ".gz":
                # BUSCO reads gzip, but some predictors stop before the trailer.
                # Verify every member, keeping the before/after digest checks.
                with gzip.open(source, "rb") as src:
                    while src.read(1024 * 1024):
                        pass
                busco_input = scratch / "input.fasta.gz"
                busco_input.symlink_to(source.absolute())
            else:
                shutil.copyfile(source, busco_input)
            support = Path(__file__).resolve().parent
            command = ["bash", "-c", 'source "$1"; gg_run_busco_with_metaeuk_modified_fas_compat "${@:2}"',
                       "gg-busco", str(support / "gg_busco.sh"), "--in", str(busco_input),
                       "--mode", contract.get("mode", "transcriptome"), "--out", "busco", "--out_path", str(scratch),
                       "--cpu", str(cpus), "--evalue", "1e-03", "--limit", "20", "--offline",
                       "--lineage_dataset", contract["lineage_path"], "--download_path", contract["download_path"]]
            with (directory / "busco.log").open("w") as log:
                subprocess.run(command, cwd=scratch, stdout=log, stderr=subprocess.STDOUT, check=True)
            summaries = sorted((scratch / "busco").glob("short_summary.specific.*.txt"))
            if len(summaries) != 1:
                raise ValueError("Expected one BUSCO specific summary")
            shutil.copyfile(summaries[0], summary)
            tables = list((scratch / "busco").glob("run_*/full_table.tsv")) + list((scratch / "busco").glob("run_*/full_table.tsv.gz"))
            if len(tables) != 1:
                raise ValueError("Expected one BUSCO full table")
            raw_table = tables[0]
            if raw_table.suffix != ".gz":
                shutil.copyfile(raw_table, full_table)
            else:
                with gzip.open(raw_table, "rb") as src, full_table.open("wb") as dst:
                    shutil.copyfileobj(src, dst)
        if digest(source) != source_hash:
            raise OSError("BUSCO input mutated during evaluation")
        if "protein_input" in key:
            _validate_admitted_input(key["protein_input"], source_hash, code,
                                     species=pair["species"], phase=phase)
        result = contracted_result(summary, contract)
        atomic_json(receipt, {"key": key, "summary_sha256": digest(summary),
                              "full_table_sha256": digest(full_table), "reused_identical_before": False,
                              **translation})
        return result


def run_one(pair, phase, report, contract, cpus, *, reuse=None):
    if contract.get("mode") == "proteins" and cpus != contract.get("cpus_per_job", cpus):
        raise ValueError("BUSCO CPU count differs from its frozen computation contract")
    if reuse is not None and not (Path(report) / "runs" / pair["species"] / phase / "receipt.json").exists():
        from refinement_busco_reuse import reuse_previous
        reuse_previous(pair, phase, report, contract, reuse, globals())
    return _run_one(pair, phase, report, contract, cpus)


def collect_model_changes(root, pairs, rescue_output=None):
    """Bind gene rescue and accepted coding-path counts to the same publication."""
    from format_species_annotation.common import parse_gff_attributes
    from plot_gene_model_refinement import verified_json
    from refinement_figure_inputs import refinement_annotations

    plan_hash = digest(root / "plan.json")
    request = json.loads((root / "plan.json").read_text())["request"]
    analysed = {r["species"] for r in pairs if r["refinement_status"] == "analysed"}
    if analysed != genomic_targets(request):
        raise ValueError("Model-count species differ from the refinement plan")
    effective = root / "effective"
    receipt_bytes = (effective / "receipt.json").read_bytes()
    publication = json.loads(receipt_bytes)
    annotations = (refinement_annotations(effective, publication, analysed)
                   if publication.get("key", {}).get("plan") == plan_hash else {})
    stats, evidence = {}, {}
    batch = FreshDigestBatch()
    anchor = request.get("rescue_output")
    if rescue_output is not None and anchor and Path(rescue_output).resolve() != Path(anchor).resolve():
        raise ValueError("Rescue support directory differs from the refinement plan")
    rescue_root = Path(rescue_output or anchor) if rescue_output or anchor else None
    # Refinement can reuse synteny anchors before any missing-gene augmentation.
    if rescue_output is None and rescue_root is not None and not (rescue_root / "augmented/receipt.json").is_file():
        rescue_root = None
    rescue_plan = augmented = None
    if rescue_root is not None:
        from rescue_model_evidence import read_json_snapshot
        rescue_plan, rescue_hash = read_json_snapshot(rescue_root / "plan.json")
        augmented, augmented_hash = read_json_snapshot(rescue_root / "augmented/receipt.json")
        if augmented["key"]["plan"] != rescue_hash:
            raise ValueError("Rescue augmentation belongs to a different plan")
        expected = request["files"].get(str(rescue_root / "plan.json"))
        if expected is not None and expected != rescue_hash:
            raise ValueError("Frozen rescue plan changed")
        hashes = batch.read([rescue_root / "plan.json", rescue_root / "augmented/receipt.json"])
        if (hashes[str(rescue_root / "plan.json")] != rescue_hash
                or hashes[str(rescue_root / "augmented/receipt.json")] != augmented_hash):
            raise ValueError("Rescue metadata changed while loading support")
    for pair in pairs:
        name = pair["species"]
        if pair["refinement_status"] == "not_analysed":
            stats[name] = {"refinement_status": "not_analysed", "prior_rescued_loci": None,
                           "accepted_repair_paths": None, "accepted_isoform_paths": None}
            continue
        source = request["sources"][name]
        member = receipted_compressed_member(publication["files"], "species_cds/" + name + ".fa")
        if (Path(pair["before"]).resolve() != Path(source["fasta"]).resolve()
                or Path(pair["after"]).resolve() != (effective / member).resolve()):
            raise ValueError("Model counts belong to different BUSCO inputs: " + name)
        metadata = verified_json(root / "catalog" / name, "catalog_metadata.json", plan_hash)
        models = verified_json(root / "predictions" / name, "predictions.json", plan_hash)
        gff = Path(source["gff"])
        source_hash = batch.read([gff])[str(gff)]
        if source_hash != metadata["sources"]["gff"]["sha256"] or source_hash != request["files"][str(gff)]:
            raise ValueError("Rescue source annotation changed: " + name)
        rescued, transcripts = {}, []
        opener = gzip.open if gff.suffix == ".gz" else open
        with opener(gff, "rt") as handle:
            for line in handle:
                if line.startswith("#"):
                    continue
                fields = line.rstrip("\n").split("\t")
                if len(fields) == 9 and fields[1:3] == ["genegalleon_rescue", "gene"]:
                    identifiers = parse_gff_attributes(fields[8]).get("ID", [])
                    if len(identifiers) != 1:
                        raise ValueError("Rescued gene lacks a unique ID: " + name)
                    rescued.setdefault(identifiers[0], set()).add(identifiers[0])
                elif len(fields) == 9 and fields[1] == "genegalleon_rescue" and fields[2] in {"mRNA", "transcript"}:
                    attr = parse_gff_attributes(fields[8])
                    if len(attr.get("ID", [])) != 1 or not attr.get("Parent"):
                        raise ValueError("Rescued transcript lacks an ID or gene parent: " + name)
                    transcripts.append((attr["ID"][0], attr["Parent"]))
        for identifier, parents in transcripts:
            for parent in parents:
                if parent in rescued:
                    rescued[parent].add(identifier)
        accepted = [m for m in models if m["status"] == "accepted"]
        stats[name] = {
            "refinement_status": "analysed", "prior_rescued_loci": len(rescued),
            "accepted_repair_paths": sum(m["change_type"] == "model_revision" for m in accepted),
            "accepted_isoform_paths": sum(m["change_type"] == "isoform_addition" for m in accepted),
        }
        evidence[name] = {"source_gff_sha256": source_hash,
                          "catalog_receipt_sha256": digest(root / "catalog" / name / "receipt.json"),
                          "prediction_receipt_sha256": digest(root / "predictions" / name / "receipt.json")}
        if name in annotations:
            stats[name]["figure_annotation"] = annotations[name]
        if rescue_root is not None:
            path_counts, path_support = classify_accepted_path_support(models, name, rescue_plan, set(request["sources"]))
            stats[name]["accepted_path_support_counts"] = path_counts
            evidence[name]["accepted_paths_support"] = path_support
            from rescue_model_evidence import read_json_snapshot
            worker = rescue_root / "rescued" / name
            receipt, receipt_hash = read_json_snapshot(worker / "receipt.json")
            expected = request["files"].get(str(worker / "receipt.json"))
            if (receipt["key"]["plan"] != rescue_hash or receipt["key"]["species"] != name
                    or augmented["key"]["rescue_receipts"].get(name) != receipt_hash
                    or (expected is not None and expected != receipt_hash)
                    or augmented["files"].get(receipted_compressed_member(
                        augmented["files"], "species_gff/" + name + ".rescue.gff3")) != source_hash):
                raise ValueError("Rescue support publication differs from the source annotation: " + name)
            models_key = frozen_model_store_key(worker, kind="accepted")
            hashes = batch.read([worker / "receipt.json", *[worker / member for member in models_key["files"]]])
            if (hashes[str(worker / "receipt.json")] != receipt_hash
                    or models_key.get("producer_receipt_sha256", receipt_hash) != receipt_hash
                    or any(receipt["files"].get(member) != expected
                           or hashes[str(worker / member)] != expected
                           for member, expected in models_key["files"].items())):
                raise ValueError("Frozen rescue models changed: " + name)
            methods = Counter()
            counts, support = classify_rescue_support(
                iter_accepted_models(worker, frozen_key=models_key, verify=False), name, rescued, rescue_plan,
                method_intersections=methods)
            stats[name]["rescue_method_intersections"] = dict(methods)
            stats[name]["rescue_support_counts"] = counts
            stats[name]["rescue_self_only_loci"] = sum(s["category"] == "self_only" for s in support.values())
            without_donor = sum(s["category"] == ORIONGENO_WITHOUT_DONOR for s in support.values())
            if without_donor:
                stats[name]["rescue_oriongeno_without_donor_loci"] = without_donor
            evidence[name].update(rescue_receipt_sha256=receipt_hash,
                                  rescue_models_sha256=receipt["files"].get("models.json"),
                                  rescue_model_members_sha256=models_key["files"],
                                  rescue_model_store_key=models_key, rescued_loci_support=support)
    batch.check()
    if digest(root / "plan.json") != plan_hash:
        raise ValueError("Refinement plan changed while collecting model counts")
    receipt_sha = hashlib.sha256(receipt_bytes).hexdigest()
    if digest(effective / "receipt.json") != receipt_sha:
        raise ValueError("Refinement publication changed while collecting model counts")
    result = {"schema": 1, "plan_sha256": plan_hash,
            "effective_receipt_sha256": receipt_sha,
            "species": stats, "evidence": evidence,
            "units": "Prior missing-gene rescue counts unique source gene loci already present before refinement; repairs and additional isoforms count accepted coding paths, not unique loci."}
    if rescue_root is not None:
        result["rescue_reference_selection"] = {
            "rescue_output": str(rescue_root), "plan_sha256": rescue_hash, "augmented_receipt_sha256": augmented_hash,
            "nearest_references": rescue_plan["nearest_references"], "common_references": rescue_plan["common_references"],
            "classification": "Supporting donors are deduplicated across all consolidated support records. A donor in both frozen reference lists supports both groups; both does not require two distinct donor species. Self-species-only loci are recorded separately and excluded from the three interspecies support groups.",
        }
    return regroup_model_support(result)


def _place_legends_below_plots(fig, axes, legend_columns, note_artist):
    """Keep full legend labels beneath their plots and clear of footer notes."""
    figure_height = fig.get_figheight()
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    legend_heights = {legend: legend.get_window_extent(renderer).height / fig.dpi
                      for _, legends in legend_columns for legend in legends}
    label_depth = max((ax.bbox.y0 - ax.get_tightbbox(renderer).y0) / fig.dpi for ax in axes)
    column_height = max(sum(legend_heights[legend] for legend in legends) + .18 * (len(legends) - 1)
                        for _, legends in legend_columns)
    note_height = note_artist.get_window_extent(renderer).height / fig.dpi
    plot_height = axes[0].get_position().height * figure_height
    footer_height = .25 + note_height + .25 + column_height + .20 + label_depth
    figure_height = (plot_height + footer_height) / fig.subplotpars.top
    fig.set_size_inches(fig.get_figwidth(), figure_height)
    fig.subplots_adjust(bottom=footer_height / figure_height)
    for ax, legends in legend_columns:
        top = ax.get_position().y0 - (label_depth + .20) / figure_height
        for legend in legends:
            legend.set_bbox_to_anchor((ax.get_position().x0, top))
            top -= (legend_heights[legend] + .18) / figure_height
    note_artist.set_position((note_artist.get_position()[0], .25 / figure_height))


def _draw_three_stage_busco(axis, rows):
    """Three thin bars per species, ordered top to bottom after y inversion."""
    for phase, offset in (("pre_rescue", -.26), ("before", 0), ("after", .26)):
        for i, row in enumerate(rows):
            result, left = row[phase + "_result"], 0
            for category, colour in zip(STATUS, STATUS_COLOURS, strict=True):
                value = 100 * result[category] / result["total"]
                axis.barh(i + offset, value, left=left, height=.18, color=colour)
                left += value
            axis.text(101, i + offset, f'{100 * result["complete"] / result["total"]:.2f}',
                      va="center", fontsize=7)


def plot_comparison(rows, output, model_changes=None):
    from textwrap import fill

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    from matplotlib.ticker import MaxNLocator

    diagnostic_view = model_changes is not None and any(
        v.get("rescue_no_support_reasons") is not None for v in model_changes["species"].values())
    if diagnostic_view:
        _validate_swissprot_diagnostics(rows, model_changes)

    stacked_rescue = stacked_paths = grouped_support = show_without_donor = False
    swissprot_view = False
    if model_changes is not None:
        stats = model_changes["species"]
        swissprot_view = True
        stacked_rescue = any(v.get("rescue_support_counts") is not None for v in stats.values())
        stacked_paths = any(v.get("accepted_path_support_counts") is not None for v in stats.values())
        grouped_support = any(v.get("rescue_support_groups") is not None or v.get("accepted_path_support_groups") is not None
                              for v in stats.values())
        if len(rows) != len(stats) or set(stats) != {r["species"] for r in rows}:
            raise ValueError("Model-count and BUSCO species membership differ")
        for row in rows:
            value = stats[row["species"]]
            if value["refinement_status"] != row["refinement_status"]:
                raise ValueError("Model-count analysis status differs from BUSCO")
            for key in ("prior_rescued_loci", "accepted_repair_paths", "accepted_isoform_paths"):
                count = value[key]
                if row["refinement_status"] == "not_analysed":
                    if count is not None:
                        raise ValueError("Unanalysed model counts must be unavailable, not zero")
                elif type(count) is not int or count < 0:
                    raise ValueError("Model counts must be nonnegative integers")
            support = value.get("rescue_support_counts")
            proteins = value.get("rescue_swissprot_groups")
            if row["refinement_status"] == "not_analysed":
                if proteins is not None:
                    raise ValueError("Unanalysed Swiss-Prot counts must be unavailable")
            elif proteins is not None:
                if (not isinstance(proteins, dict) or set(proteins) != set(SWISSPROT_GROUPS)
                        or any(type(c) is not int or c < 0 for c in proteins.values())
                        or sum(proteins.values()) != value["prior_rescued_loci"]):
                    raise ValueError("Swiss-Prot groups must sum to the rescued gene count")
            repeats = value.get("rescue_repeat_groups")
            if row["refinement_status"] == "not_analysed":
                if repeats is not None:
                    raise ValueError("Unanalysed repeat counts must be unavailable")
            elif repeats is not None:
                if (not isinstance(repeats, dict) or set(repeats) != set(REPEAT_GROUPS)
                        or any(type(c) is not int or c < 0 for c in repeats.values())
                        or sum(repeats.values()) != value["prior_rescued_loci"]):
                    raise ValueError("Repeat groups must sum to the rescued gene count")
            without_donor = value.get("rescue_oriongeno_without_donor_loci", 0)
            if type(without_donor) is not int or without_donor < 0:
                raise ValueError("Invalid count of OrionGeno loci without donor support")
            show_without_donor |= without_donor > 0
            if row["refinement_status"] == "not_analysed":
                if support is not None or value.get("rescue_self_only_loci") is not None or without_donor:
                    raise ValueError("Unanalysed rescue support counts must be unavailable")
            elif stacked_rescue:
                self_only = value.get("rescue_self_only_loci", 0)
                if (not isinstance(support, dict) or set(support) != set(RESCUE_SUPPORT)
                        or any(type(c) is not int or c < 0 for c in support.values())
                        or type(self_only) is not int or self_only < 0
                        or sum(support.values()) + self_only + without_donor != value["prior_rescued_loci"]):
                    raise ValueError("Rescue support categories must sum to the rescued gene count")
            path_support = value.get("accepted_path_support_counts")
            if row["refinement_status"] == "not_analysed":
                if path_support is not None:
                    raise ValueError("Unanalysed coding-path support counts must be unavailable")
            elif stacked_paths:
                if (not isinstance(path_support, dict) or set(path_support) != set(PATH_SUPPORT)
                        or any(type(c) is not int or c < 0 for c in path_support.values())
                        or sum(path_support.values()) != value["accepted_repair_paths"] + value["accepted_isoform_paths"]):
                    raise ValueError("Coding-path support categories must sum to the accepted path count")
            for key, categories, stacked, total in (
                ("rescue_support_groups", (*SUPPORT_GROUPS, ORIONGENO_WITHOUT_DONOR) if without_donor else SUPPORT_GROUPS,
                 stacked_rescue, value["prior_rescued_loci"]),
                ("accepted_path_support_groups", PATH_SUPPORT_GROUPS, stacked_paths,
                 None if row["refinement_status"] == "not_analysed" else value["accepted_repair_paths"] + value["accepted_isoform_paths"]),
            ):
                groups = value.get(key)
                if row["refinement_status"] == "not_analysed" or not stacked:
                    if groups is not None:
                        raise ValueError("Support groups must be unavailable without analysed source counts")
                elif grouped_support:
                    if (not isinstance(groups, dict) or set(groups) != set(categories)
                            or any(type(c) is not int or c < 0 for c in groups.values()) or sum(groups.values()) != total):
                        raise ValueError("S/R/P support groups must sum to the source model count")
                    if key == "rescue_support_groups" and groups.get(ORIONGENO_WITHOUT_DONOR, 0) != without_donor:
                        raise ValueError("Rescue groups disagree on OrionGeno loci without donor support")
    staged = any("pre_rescue_result" in row for row in rows)
    if staged:
        if not all("pre_rescue_result" in row for row in rows):
            raise ValueError("Three-stage BUSCO requires all three phases for every species")
        for row in rows:
            staged_result({k: v for k, v in row.items() if not k.endswith("_result")},
                          row["before_result"], row["after_result"], row["pre_rescue_result"])
        if model_changes is not None:
            from gene_model_improvement_plot import plot_staged_comparison
            plot_staged_comparison(rows, output, model_changes)
            if diagnostic_view:
                plot_swissprot_diagnostics(rows, output, model_changes)
            return
    extra = model_changes is not None
    support_legend = stacked_rescue or stacked_paths
    margin_left = .20 if extra else .24
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11 if extra else 10, "svg.fonttype": "none"})
    support_note_space = 1.5 if swissprot_view else 0
    figure_height = max(8, .52 * len(rows) + 5) + support_note_space if extra else max(6, .43 * len(rows) + 2)
    ratios = ([1.65, .65, .75, .9] if extra else [1.65, .8]) if staged else ([1, 1, .65, .75, .9] if extra else [1, 1, .65])
    fig, axes = plt.subplots(1, len(ratios), figsize=(25 if extra else 19, figure_height),
                             gridspec_kw={"width_ratios": ratios, "wspace": .16 if extra else .12}, sharey=True)
    if extra:
        # Semantic indexing remains BUSCO, change, rescue, refinement. Move
        # the two evidence panels to the first two physical positions.
        physical_axes = axes
        axes = [*physical_axes[2:], *physical_axes[:2]]
    busco_axes = axes[:1] if staged else axes[:2]
    delta_axis = axes[len(busco_axes)]
    evidence_axes = axes[len(busco_axes) + 1:]
    rescue_axis, path_axis = evidence_axes if extra else (None, None)
    if staged:
        _draw_three_stage_busco(busco_axes[0], rows)
    colors = STATUS_COLOURS
    for i, row in enumerate(rows):
        if row["refinement_status"] == "not_analysed":
            for ax in axes:
                ax.axhspan(i - .48, i + .48, color="#eef0f3", zorder=0)
        for j, phase in enumerate(() if staged else ("before", "after")):
            result, left = row[phase + "_result"], 0
            for category, color in zip(STATUS, colors, strict=True):
                value = 100 * result[category] / result["total"]
                axes[j].barh(i, value, left=left, color=color, height=.7)
                left += value
            axes[j].text(101, i, f'{100 * result["complete"] / result["total"]:.2f}', va="center", fontsize=9)
        delta = row["delta_complete_pp"]
        delta_axis.barh(i, delta, color="#2a8d75" if delta >= 0 else "#b85250", height=.65)
        delta_axis.text(.98, i, f'{row["delta_complete"]:+d} ({delta:+.2f} pp)',
                     transform=delta_axis.get_yaxis_transform(), ha="right", va="center", fontsize=9)
        if extra:
            value = stats[row["species"]]
            if row["refinement_status"] == "not_analysed":
                for ax in evidence_axes:
                    ax.text(.03, i, "Not analysed", transform=ax.get_yaxis_transform(), va="center", color="#657585", fontsize=9)
            else:
                rescued = value["prior_rescued_loci"]
                repair, isoform = value["accepted_repair_paths"], value["accepted_isoform_paths"]
                rescue_y = i - .20
                if stacked_rescue:
                    offset = 0
                    support = value["rescue_support_groups"] if grouped_support else {
                        **value["rescue_support_counts"], "self_only": value.get("rescue_self_only_loci", 0)}
                    categories = SUPPORT_GROUPS if grouped_support else (*RESCUE_SUPPORT, "self_only")
                    group_colors = SUPPORT_GROUP_COLOURS if grouped_support else (*RESCUE_SUPPORT_COLOURS, RESCUE_SELF_COLOUR)
                    for category, color in zip(categories, group_colors, strict=True):
                        count = support[category]
                        rescue_axis.barh(rescue_y, count, left=offset, color=color, height=.32)
                        offset += count
                    count = value.get("rescue_oriongeno_without_donor_loci", 0)
                    if count:
                        rescue_axis.barh(rescue_y, count, left=offset, color=RESCUE_NO_DONOR_COLOUR, height=.32)
                else:
                    rescue_axis.barh(rescue_y, rescued, color="#5275b5", height=.32)
                rescue_axis.annotate(str(rescued), (rescued, rescue_y),
                                 xytext=(4, 0), textcoords="offset points", va="center", fontsize=9)
                lower_groups = SWISSPROT_GROUPS if swissprot_view else REPEAT_GROUPS
                lower_colours = SWISSPROT_COLOURS if swissprot_view else REPEAT_GROUP_COLOURS
                repeats = value.get("rescue_swissprot_groups" if swissprot_view else "rescue_repeat_groups") or {
                    **dict.fromkeys(lower_groups, 0), "not_assessed": rescued}
                offset = 0
                for category, color in zip(lower_groups, lower_colours, strict=True):
                    rescue_axis.barh(i + .20, repeats[category], left=offset, color=color, height=.32,
                                 hatch="///" if category == "not_assessed" else None)
                    offset += repeats[category]
                rescue_axis.annotate(str(rescued), (rescued, i + .20), xytext=(4, 0),
                                 textcoords="offset points", va="center", fontsize=9)
                type_y = i - .20 if stacked_paths else i
                height = .32 if stacked_paths else .7
                path_axis.barh(type_y, repair, color="#187d97", height=height)
                path_axis.barh(type_y, isoform, left=repair, color="#d38b21", height=height)
                path_axis.annotate(f"{repair} / {isoform}", (repair + isoform, type_y), xytext=(4, 0),
                                 textcoords="offset points", va="center", fontsize=9)
                if stacked_paths:
                    offset = 0
                    support = value["accepted_path_support_groups"] if grouped_support else value["accepted_path_support_counts"]
                    categories = PATH_SUPPORT_GROUPS if grouped_support else PATH_SUPPORT
                    group_colors = PATH_SUPPORT_GROUP_COLOURS if grouped_support else PATH_SUPPORT_COLOURS
                    for category, color in zip(categories, group_colors, strict=True):
                        count = support[category]
                        path_axis.barh(i + .20, count, left=offset, color=color, height=.32)
                        offset += count
                    path_axis.annotate(str(offset), (offset, i + .20), xytext=(4, 0),
                                     textcoords="offset points", va="center", fontsize=9)
    labels = [r["species"].replace("_", " ") + ("  [not analysed]" if r["refinement_status"] == "not_analysed" else "") for r in rows]
    label_axis = rescue_axis if extra else axes[0]
    for axis in axes:
        axis.tick_params(axis="y", labelleft=axis is label_axis)
    label_axis.set_yticks(range(len(rows)), labels)
    label_axis.invert_yaxis()
    titles = (["BUSCO: before rescue / after rescue /\nafter refinement (top to bottom)",
               "Refinement change\nin Complete BUSCOs"] if staged else
              ["Before refinement", "After refinement", "Change in complete BUSCOs"])
    if extra:
        titles += ["Missing-gene rescue", "Gene-model refinement\n(Accepted coding paths)"]
    for ax, title in zip(axes, titles, strict=True):
        ax.set_title(title, fontweight="bold", pad=16, fontsize=11 if extra else 12)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.grid(axis="x", alpha=.15)
        ax.set_axisbelow(True)
        ax.tick_params(axis="y", length=0)
    for ax in busco_axes:
        ax.set_xlim(0, 116)
        ax.set_xticks([0, 25, 50, 75, 100])
        ax.set_xlabel("BUSCO groups (%)     C (%) at right")
    limit = max(1, max(abs(r["delta_complete_pp"]) for r in rows) * 1.2)
    delta_axis.set_xlim(-limit, limit * 2.5)
    delta_axis.axvline(0, color="#647383", linewidth=.7)
    delta_axis.set_xlabel("Percentage points (pp)")
    if extra:
        rescued_max = max((v["prior_rescued_loci"] or 0) for v in stats.values())
        paths_max = max((v["accepted_repair_paths"] or 0) + (v["accepted_isoform_paths"] or 0) for v in stats.values())
        rescue_axis.set_xlim(0, max(1, rescued_max) * 1.25)
        path_axis.set_xlim(0, max(1, paths_max) * 1.65)
        for ax in evidence_axes:
            ax.xaxis.set_major_locator(MaxNLocator(nbins=4, integer=True))
        rescue_axis.set_xlabel(("Upper: donors; lower: Swiss-Prot" if swissprot_view else "Upper: support; lower: repeats")
                          + "\nPreviously rescued gene loci")
        path_axis.set_xlabel("Upper: repair / isoform; lower: support" if stacked_paths else "Accepted paths; labels: repair / isoform")
    # Reserve footer space in inches so legends/notes stay separated for both
    # small cohorts and whole-dataset figures.
    fig.subplots_adjust(left=margin_left, right=.98, top=.86 if staged else .90,
                        bottom=(4.6 + support_note_space) / figure_height if extra else .14)
    fig.suptitle("Representative CDS completeness and gene-model improvement" if extra else
                 "Representative CDS completeness before and after refinement", x=margin_left, ha="left", y=.98, fontsize=17, fontweight="bold")
    identity = rows[0]["before_result"]
    fig.text(margin_left, .94, f'BUSCO {identity["busco_version"]}; {identity["lineage"]} ({identity["lineage_creation_date"]}); '
             f'n = {identity["total"]}; transcriptome mode; one representative per locus', fontsize=10)
    legend_columns = []
    if extra:
        def local_legend(ax, handles, labels, title, ncol=1):
            legend = fig.legend(handles, [fill(label, 30) for label in labels], title=fill(title, 30),
                                loc="upper left", bbox_to_anchor=(ax.get_position().x0, .5),
                                ncol=ncol, frameon=False, borderaxespad=0, fontsize=10, title_fontsize=10)
            return legend

        legend_columns.append((axes[0], [local_legend(axes[0], [Patch(facecolor=c) for c in colors],
                                                     STATUS_LABELS, "BUSCO status", ncol=2)]))
        rescue_legends = []
        if stacked_rescue:
            group_colors = SUPPORT_GROUP_COLOURS if grouped_support else (*RESCUE_SUPPORT_COLOURS, RESCUE_SELF_COLOUR)
            group_labels = SUPPORT_GROUP_LABELS if grouped_support else (*RESCUE_SUPPORT_LABELS, RESCUE_SELF_LABEL)
            if show_without_donor:
                group_colors = (*group_colors, RESCUE_NO_DONOR_COLOUR)
                group_labels = (*group_labels, RESCUE_NO_DONOR_LABEL)
            rescue_legends.append(local_legend(rescue_axis, [Patch(facecolor=c) for c in group_colors], group_labels,
                                                "Supporting donor groups (upper rescue bars)"))
        else:
            rescue_legends.append(local_legend(rescue_axis, [Patch(facecolor="#5275b5")],
                                                ["Previously rescued gene loci"], "Upper rescue bars"))
        path_legends = [local_legend(path_axis, [Patch(facecolor=c) for c in ("#187d97", "#d38b21")],
                                    ["Repair coding paths", "Additional isoform paths"], "Coding-path type (upper bars)")]
        if stacked_paths:
            group_colors = PATH_SUPPORT_GROUP_COLOURS if grouped_support else PATH_SUPPORT_COLOURS
            group_labels = PATH_SUPPORT_GROUP_LABELS if grouped_support else PATH_SUPPORT_LABELS
            path_legends.append(local_legend(path_axis, [Patch(facecolor=c) for c in group_colors], group_labels,
                                              "Supporting donor groups (lower coding-path bars)"))
        legend_columns.extend(((rescue_axis, rescue_legends), (path_axis, path_legends)))
    else:
        fig.legend([Patch(facecolor=c) for c in colors], STATUS_LABELS,
                   loc="lower left", bbox_to_anchor=(margin_left, .065), ncol=4, frameon=False)
    if extra:
        lower_groups = SWISSPROT_GROUPS if swissprot_view else REPEAT_GROUPS
        lower_colours = SWISSPROT_COLOURS if swissprot_view else REPEAT_GROUP_COLOURS
        lower_labels = SWISSPROT_LABELS if swissprot_view else REPEAT_GROUP_LABELS
        rescue_legends.append(local_legend(rescue_axis, [Patch(facecolor=c, hatch="///" if k == "not_assessed" else None)
                              for k, c in zip(lower_groups, lower_colours, strict=True)], lower_labels,
                              "Swiss-Prot protein support (lower rescue bars)" if swissprot_view else
                              "Repeat annotation (lower rescue bars; any CDS overlap)"))
    note = "Grey rows: excluded from structural refinement; unchanged CDS are still evaluated by BUSCO.\n"
    note += ("Within each species, top to bottom: before rescue; after missing-gene rescue; after refinement. Values at right: Complete (%)."
             if staged else "Before = refinement source CDS (including earlier rescued genes); after = selected DNA CDS, not all isoforms.")
    if extra:
        note += "\nRescue counts are added gene loci; repair / isoform counts are accepted paths and may share a locus."
        note += "\nRescue donors support retained paths within a locus; coding-path donor support is path-specific."
    if support_legend:
        if grouped_support:
            note += "\nDonor groups: self species, nearest relatives and phylogenetically balanced references. Target RNA is separate from self-species homology."
            note += "\nMultiple = at least two support types; a donor in both frozen reference lists supplies both reference groups."
        else:
            note += "\nBoth = support from both frozen reference groups; a donor belonging to both lists also qualifies."
            note += "\nSelf-species only = no interspecies support; mixed self/interspecies support uses the interspecies group."
    if stacked_paths:
        note += ("\nOnly = exactly one donor group; other interspecies only = support outside all three groups. Additional unselected donors remain in the evidence."
                 if grouped_support else
                 "\nLower bars count each accepted path once by donor-group membership; other-only = no selected-group donor. Target RNA is separate.")
    elif stacked_rescue:
        note += " Labels: total loci."
    if extra:
        if swissprot_view:
            parameters = model_changes.get("swissprot_evidence", {}).get("parameters", {})
            required = {"evalue", "query_coverage", "target_coverage", "minimum_alignment", "score_fraction", "max_hits", "sensitivity"}
            if required <= parameters.keys():
                note += (f'\nSwiss-Prot support: E-value <= {parameters["evalue"]:.3g}; paired residues >= {parameters["minimum_alignment"]:g} aa; '
                         f'query coverage >= {100 * parameters["query_coverage"]:g}%; target coverage >= {100 * parameters["target_coverage"]:g}%.'
                         f'\nBit score >= {100 * parameters["score_fraction"]:g}% of the best qualifying hit; coverage counts paired non-gap residues.'
                         f'\nMMseqs2 search: sensitivity {parameters["sensitivity"]:g}; max hits {parameters["max_hits"]:g}; no sequence-identity cutoff.')
            else:
                note += "\nSwiss-Prot support/search thresholds were not recorded in this supplied summary."
            note += ("\nTE indicators: explicit TE protein names, exact Transposable element keyword, or transposase activity GO term."
                     "\nTE silencing/regulation GO terms or the Transposition keyword alone are not TE indicators."
                     "\nOther = informative protein annotation lacking TE indicators; non-TE uncharacterized/hypothetical hits without GO/EC are uninformative."
                     "\nTE-only / other-only / both: union of qualifying support across published coding sequences; each locus counts once.")
            note += "\nNo informative = no qualifying TE/other support; not assessed = uncertain translation."
        note += ("\nSwiss-Prot support is advisory; other support does not establish host function; no support does not exclude TE origin."
                 if swissprot_view else
                 "\nRepeat overlap is advisory, not proof of TE origin; no hit does not establish a true gene. Missing annotation = not assessed.")
    note_artist = fig.text(margin_left, .25 / figure_height if extra else .025, note, fontsize=10)
    if extra:
        _place_legends_below_plots(fig, axes, legend_columns, note_artist)
    for suffix in ("png", "svg", "pdf"):
        fig.savefig(output / ("busco_comparison." + suffix), dpi=180, facecolor="white")
    plt.close(fig)
    if any("pre_rescue_result" in row for row in rows):
        plot_three_stage(rows, output)
    if diagnostic_view:
        plot_swissprot_diagnostics(rows, output, model_changes)


def plot_three_stage(rows, output):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    if not all("pre_rescue_result" in row for row in rows):
        raise ValueError("Three-stage BUSCO requires all three phases for every species")
    for row in rows:
        staged_result({k: v for k, v in row.items() if not k.endswith("_result")},
                      row["before_result"], row["after_result"], row["pre_rescue_result"])
    height = max(7, .48 * len(rows) + 3)
    fig, axes = plt.subplots(1, 2, figsize=(13, height), sharey=True,
                             gridspec_kw={"width_ratios": [2.3, 1]})
    y = list(range(len(rows)))
    _draw_three_stage_busco(axes[0], rows)
    axes[0].set_xlim(0, 118)
    axes[0].set_xticks([0, 25, 50, 75, 100])
    axes[0].set_title("Before rescue / After rescue / After refinement\nTop to bottom within each species", fontsize=11)
    axes[0].set_xlabel("BUSCO (%)     Complete (%) at right")
    axes[0].set_yticks(y, [r["species"].replace("_", " ") +
                         (" (not analysed)" if r["refinement_status"] == "not_analysed" else "") for r in rows], fontsize=9)
    axes[0].invert_yaxis()
    for offset, key, label, colour in ((-.17, "delta_rescue_complete", "Rescue", "#37956f"),
                                       (.17, "delta_complete", "Refinement", "#5275b5")):
        axes[1].barh([i + offset for i in y], [r[key] for r in rows], height=.28, label=label, color=colour)
    axes[1].axvline(0, color="#777777", linewidth=.7)
    axes[1].set_title("Change in complete groups", fontsize=11)
    axes[1].set_xlabel("BUSCO group count")
    for axis in axes:
        axis.spines[["top", "right"]].set_visible(False)
        for i, row in enumerate(rows):
            if row["refinement_status"] == "not_analysed":
                axis.axhspan(i - .42, i + .42, color="#eeeeee", zorder=-1)
    fig.suptitle("BUSCO across gene-model improvement stages", fontsize=16, y=.975)
    identity = rows[0]["before_result"]
    fig.text(.03, .93, f'BUSCO {identity["busco_version"]}; {identity["lineage"]}; '
             f'{identity["total"]} groups. Same frozen lineage, tools and predictor parameters in every phase.', fontsize=9)
    fig.subplots_adjust(left=.34, right=.97, bottom=.12, top=.87, wspace=.28)
    status_legend = fig.legend([Patch(color=c) for c in STATUS_COLOURS], STATUS_LABELS,
                              loc="upper left", bbox_to_anchor=(.34, .5), ncol=2, frameon=False, fontsize=9, borderaxespad=0)
    change_legend = fig.legend(*axes[1].get_legend_handles_labels(), loc="upper left",
                              bbox_to_anchor=(axes[1].get_position().x0, .5), frameon=False, fontsize=9, borderaxespad=0)
    note_artist = fig.text(.03, .015, "Grey rows: structure improvement not analysed; CDS retained unchanged and included in BUSCO.", fontsize=9)
    _place_legends_below_plots(fig, axes, [(axes[0], [status_legend]), (axes[1], [change_legend])], note_artist)
    for suffix in ("png", "svg", "pdf"):
        fig.savefig(output / ("busco_three_stage." + suffix), dpi=180, facecolor="white")
    plt.close(fig)


def _validate_swissprot_diagnostics(rows, changes):
    from rescue_swissprot_evidence import NO_SUPPORT_REASONS

    stats = changes["species"]
    if not rows or len(rows) != len(stats) or {r["species"] for r in rows} != set(stats):
        raise ValueError("Swiss-Prot diagnostic species membership differs")
    fields = (("rescue_partial_te_groups", ("primary_te_support", "partial_te_only", "no_te_support", "not_assessed")),
              ("rescue_no_support_reasons", NO_SUPPORT_REASONS), ("rescue_swissprot_groups", SWISSPROT_GROUPS))
    for row in rows:
        value = stats[row["species"]]
        if value.get("refinement_status") != row["refinement_status"]:
            raise ValueError("Swiss-Prot diagnostic analysis status differs")
        if row["refinement_status"] == "not_analysed":
            if value.get("prior_rescued_loci") is not None or any(value.get(field) is not None for field, _ in fields):
                raise ValueError("Unanalysed Swiss-Prot diagnostics must be unavailable")
            continue
        for field, keys in fields:
            counts = value.get(field)
            if (not isinstance(counts, dict) or set(counts) != set(keys)
                    or any(type(c) is not int or c < 0 for c in counts.values())):
                raise ValueError("Incomplete or invalid Swiss-Prot diagnostic counts: " + row["species"])
        groups, reasons, proteins = (value[field] for field, _ in fields)
        total = value.get("prior_rescued_loci")
        if (type(total) is not int or total < 0 or sum(groups.values()) != total or sum(proteins.values()) != total
                or sum(reasons.values()) != proteins["no_informative_hit"]
                or groups["primary_te_support"] != proteins["te_only"] + proteins["both"]
                or groups["not_assessed"] != proteins["not_assessed"]):
            raise ValueError("Swiss-Prot diagnostic counts disagree with rescued loci: " + row["species"])


def plot_swissprot_diagnostics(rows, output, changes):
    """Plot partial TE flags and mutually exclusive no-support explanations."""
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    from rescue_swissprot_evidence import NO_SUPPORT_REASONS
    _validate_swissprot_diagnostics(rows, changes)
    groups = ("primary_te_support", "partial_te_only", "no_te_support", "not_assessed")
    labels = ("Primary TE support", "Partial TE flag only", "No TE support / flag", "Translation not assessed")
    colours = ("#b45158", "#d99843", "#477b80", "#d6dbe1")
    reason_labels = ("No returned hit", "Weak hit", "Short hit (coverage passed)", "Partial hit (coverage failed)", "Annotation unknown")
    reason_colours = ("#c7cdd4", "#9a6ab2", "#d99843", "#5275b5", "#477b80")
    height = max(9, .38 * len(rows) + 4)
    fig, axes = plt.subplots(1, 2, figsize=(17, height), sharey=True)
    for axis, keys, palette, field, title in (
            (axes[0], groups, colours, "rescue_partial_te_groups", "TE homology: primary support and partial flags"),
            (axes[1], NO_SUPPORT_REASONS, reason_colours, "rescue_no_support_reasons", "No informative support: failure reasons")):
        left = [0] * len(rows)
        for key, colour in zip(keys, palette, strict=True):
            values = [changes["species"][r["species"]].get(field, {}).get(key, 0)
                      if r["refinement_status"] != "not_analysed" else 0 for r in rows]
            axis.barh(range(len(rows)), values, left=left, height=.68, color=colour)
            left = [a + b for a, b in zip(left, values, strict=True)]
        for i, row in enumerate(rows):
            if row["refinement_status"] == "not_analysed":
                axis.axhspan(i - .42, i + .42, color="#eeeeee")
                axis.text(.01, i, "Not analysed", transform=axis.get_yaxis_transform(), va="center", fontsize=9)
            else:
                axis.text(left[i], i, f"  {left[i]}", va="center", fontsize=8)
        axis.set_title(title, fontsize=11)
        axis.set_xlabel("Rescued gene loci")
        axis.spines[["top", "right"]].set_visible(False)
        axis.margins(x=.12)
    axes[0].set_yticks(range(len(rows)), [r["species"].replace("_", " ") for r in rows], fontsize=9)
    axes[0].invert_yaxis()
    fig.suptitle("Swiss-Prot evidence diagnostics for missing-gene rescue", fontsize=16, y=.985)
    legend_columns = []
    for ax, keys, palette in ((axes[0], labels, colours), (axes[1], reason_labels, reason_colours)):
        legend = fig.legend([Patch(color=c) for c in palette], keys, loc="upper left",
                            bbox_to_anchor=(ax.get_position().x0, .5), ncol=1, fontsize=9, frameon=False, borderaxespad=0)
        legend_columns.append((ax, [legend]))
    p = changes["swissprot_evidence"]["parameters"]
    note = (f'Primary TE support: E <= {p["evalue"]:g}; paired residues >= {p["minimum_alignment"]:g} aa; '
            f'query/target coverage >= {100*p["query_coverage"]:g}%/{100*p["target_coverage"]:g}%; '
            f'bit score >= {100*p["score_fraction"]:g}% of best qualifying hit.\n'
            f'Partial TE flag: same E, paired-length and query-coverage thresholds; target coverage < {100*p["target_coverage"]:g}%; '
            'any returned rank, without a competing-score filter.\n'
            'TE labels: explicit TE protein name, exact Transposable element keyword, or transposase activity GO; flags do not prove TE origin.\n'
            'Reasons apply only to no informative support: no hit; all E fail; E+coverage pass but length fails; coverage fails; or qualifying annotation unknown.\n'
            'Per locus, the most informative coding-sequence reason takes priority (annotation unknown > partial > short > weak > no hit).\n'
            f'MMseqs2: search E <= {p.get("search_evalue", p["evalue"]):g}; sensitivity {p["sensitivity"]:g}; '
            f'max hits {p["max_hits"]:g}. No identity cutoff; short-protein thresholds are unchanged. Grey rows were not analysed.')
    note_artist = fig.text(.03, .025, note, fontsize=9, linespacing=1.5)
    fig.subplots_adjust(left=.24, right=.97, bottom=.2, top=.90, wspace=.24)
    _place_legends_below_plots(fig, axes, legend_columns, note_artist)
    for suffix in ("png", "svg", "pdf"):
        fig.savefig(output / ("rescue_swissprot_diagnostics." + suffix), dpi=180, facecolor="white")
    plt.close(fig)


def connect_rescue_swissprot(changes, directory=None, *, report=None, options=None):
    """Auto-bind the completed rescue audit; never substitute repeat evidence.

    API redraws can represent a historical missing audit as unassessed. The
    command-line default requires an audit when completed rescue inputs exist;
    supplied DB/cache settings can generate it without rerunning BUSCO.
    """
    if changes is None:
        return changes
    if options is not None and options.no_rescue_swissprot:
        return changes
    anchor = changes.get("rescue_reference_selection", {}).get("rescue_output")
    if directory is None and anchor:
        sibling = Path(str(Path(anchor)) + ".swissprot")
        if sibling.exists():
            directory = sibling
        elif report is not None and (Path(report) / "rescue_swissprot").exists():
            directory = Path(report) / "rescue_swissprot"
    if directory is not None and (Path(directory) / "receipt.json").is_file():
        return collect_rescue_swissprot_evidence(changes, directory)
    if directory is not None and Path(directory).exists():
        raise ValueError("Incomplete Swiss-Prot audit: " + str(directory))
    if options is not None and options.swissprot_db_prefix is not None:
        from rescue_swissprot_evidence import DEFAULTS, audit
        if not anchor:
            raise ValueError("Swiss-Prot search requires a completed rescue publication")
        destination = Path(directory) if directory is not None else Path(report) / "rescue_swissprot"
        request = argparse.Namespace(rescue_output=Path(anchor), output=destination,
                                     db_prefix=options.swissprot_db_prefix, metadata=options.swissprot_metadata,
                                     cache=options.swissprot_cache, cpus=options.cpus,
                                     memory_gb=options.swissprot_memory_gb, scratch=None,
                                     **(DEFAULTS | {"search_evalue": None}))
        audit(request)
        return collect_rescue_swissprot_evidence(changes, destination)
    if directory is not None or (options is not None and anchor):
        raise ValueError("Swiss-Prot audit is required for rescued loci. Supply --rescue-swissprot-dir, "
                         "or --swissprot-db-prefix/--swissprot-metadata/--swissprot-cache to run the audit. "
                         "Use --no-rescue-swissprot only to request explicitly unassessed protein support.")
    return changes


def render_existing(report, root=None, rescue_output=None, rescue_evidence_dir=None, rescue_swissprot_dir=None,
                    *, swissprot_options=None):
    """Redraw a historical evaluation without executing its predictor again."""
    boundary = FreshDigestBatch()
    boundary.read([report / "busco_comparison.json", report / "contract.json"])
    value = json.loads((report / "busco_comparison.json").read_text())
    frozen = json.loads((report / "contract.json").read_text())
    pairs = {p["species"]: p for p in frozen["pairs"]}
    rows = value["species"]
    if (not rows or value["contract"] != frozen["contract"] or len(pairs) != len(frozen["pairs"])
            or len(rows) != len(pairs) or {r["species"] for r in rows} != set(pairs)):
        raise ValueError("Comparison contract or species membership changed")
    paths = [report / "busco_comparison.json", report / "contract.json"]
    for pair in pairs.values():
        for phase in phases(pair):
            directory = report / "runs" / pair["species"] / phase
            paths.extend([pair[phase], directory / "receipt.json", directory / "summary.txt"])
            if (directory / "full_table.tsv").is_file():
                paths.append(directory / "full_table.tsv")
            if frozen["contract"].get("mode") == "proteins":
                paths.extend([directory / "protein.faa", directory / "translation_audit.json"])
                if "protein_inputs" in pair:
                    descriptor = pair["protein_inputs"][phase]
                    paths.extend([descriptor["protein_path"], descriptor["audit_path"]])
    hashes = boundary.read(paths)
    verified_tables = 0
    for row in rows:
        pair = pairs[row["species"]]
        for phase in phases(pair):
            directory = report / "runs" / pair["species"] / phase
            saved = json.loads((directory / "receipt.json").read_text())
            current_result = read_result(directory / "summary.txt")
            original_result = row[phase + "_result"]
            # The original source path remains provenance in the saved rows.
            # A relocated report has the same scores, bound by the summary hash.
            current_scores = {k: v for k, v in current_result.items() if k != "source"}
            original_scores = {k: v for k, v in original_result.items() if k != "source"}
            if (saved["key"]["contract"] != frozen["contract"]
                    or saved["key"]["source_sha256"] != hashes[str(pair[phase])]
                    or saved["summary_sha256"] != hashes[str(directory / "summary.txt")]
                    or current_scores != original_scores):
                raise ValueError("Comparison input or score changed")
            # Summary-only historical publications remain renderable as such.
            if "full_table_sha256" in saved:
                if hashes.get(str(directory / "full_table.tsv")) != saved["full_table_sha256"]:
                    raise ValueError("Comparison full table changed")
                verified_tables += 1
            if frozen["contract"].get("mode") == "proteins":
                if saved["key"] != protein_input_identity(pair, phase, frozen["contract"], hashes[str(pair[phase])]):
                    raise ValueError("Comparison admitted protein identity changed")
                verify_translation(directory, saved)
                contracted_result(directory / "summary.txt", frozen["contract"])
        if staged_result(pair, row["before_result"], row["after_result"], row.get("pre_rescue_result")) != row:
            raise ValueError("Comparison delta changed")
    changes = collect_model_changes(root, rows, rescue_output) if root is not None else None
    if changes is not None:
        collect_rescue_repeat_evidence(changes, rescue_evidence_dir)
        connect_rescue_swissprot(changes, rescue_swissprot_dir, report=report, options=swissprot_options)
        boundary.check()
        atomic_json(report / "model_change_summary.json", changes)
    boundary.check()
    plot_comparison(rows, report, changes)
    boundary.check()
    atomic_json(report / "rendering_provenance.json", {
        "comparison_sha256": hashes[str(report / "busco_comparison.json")],
        "evaluation_contract": frozen["contract"], "renderer_sha256": digest(Path(__file__)),
        "verified_full_tables": verified_tables, "predictor_executed": False,
        "model_change_summary_sha256": digest(report / "model_change_summary.json") if changes is not None else None,
    })
    return rows


def busco_version():
    """Probe BUSCO in private scratch, including its import-time logger writes.

    Scheduler packages and the caller's home may be read-only. Even --version
    initialises BUSCO's logger; it must not create files in either location.
    This probe performs no evaluation and cannot change the numerical contract.
    """
    import os

    with tempfile.TemporaryDirectory(prefix="gg-busco-version-") as directory:
        # NFS can inherit 0777 despite mkdtemp's requested 0700. Establish the
        # owned scratch boundary before the tool creates its logger/cache.
        descriptor = os.open(directory, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
        try:
            before = os.fstat(descriptor)
            if before.st_uid != os.getuid():
                raise OSError("BUSCO version scratch owner changed")
            os.fchmod(descriptor, 0o700)
            after, current = os.fstat(descriptor), os.stat(directory, follow_symlinks=False)
            if (after.st_mode & 0o7777 != 0o700 or after.st_uid != before.st_uid
                    or (current.st_dev, current.st_ino, current.st_uid, current.st_mode)
                    != (before.st_dev, before.st_ino, before.st_uid, after.st_mode)):
                raise OSError("BUSCO version scratch boundary changed")
        finally:
            os.close(descriptor)
        environment = dict(os.environ, MPLCONFIGDIR=directory)
        return subprocess.check_output(["busco", "--version"], text=True,
                                       cwd=directory, env=environment, timeout=30).strip()


def evaluate(pairs, report, lineage, download_path, cpus=4, jobs=1, model_changes=None,
             mode="transcriptome", genetic_codes=None, protein_inputs=None,
             reuse_report=None, reuse_producer=None):
    if not pairs:
        raise ValueError("Empty BUSCO comparison")
    if mode not in {"transcriptome", "proteins"}:
        raise ValueError("Unsupported BUSCO mode: " + str(mode))
    if mode == "proteins":
        if not isinstance(genetic_codes, dict) or set(genetic_codes) != {pair["species"] for pair in pairs}:
            raise ValueError("Protein mode requires one genetic code for every species")
        for code in genetic_codes.values():
            protein_genetic_code(code)
    elif genetic_codes is not None:
        raise ValueError("Genetic codes are used only in explicit protein mode")
    if protein_inputs is not None:
        if mode != "proteins":
            raise ValueError("Admitted inputs require protein mode")
        if (not isinstance(protein_inputs, dict)
                or set(protein_inputs) != {pair["species"] for pair in pairs}
                or any(not isinstance(protein_inputs[pair["species"]], dict)
                       or set(protein_inputs[pair["species"]]) != set(phases(pair))
                       or any(not isinstance(protein_inputs[pair["species"]][phase], dict)
                              for phase in phases(pair)) for pair in pairs)):
            raise ValueError("Admitted protein inputs must cover every species and phase")
        pairs = [dict(pair, protein_inputs=copy.deepcopy(protein_inputs[pair["species"]])) for pair in pairs]
    elif any("protein_inputs" in pair for pair in pairs):
        raise ValueError("Provide admitted protein inputs explicitly")
    report.mkdir(parents=True, exist_ok=True)
    files = sorted(p for p in lineage.rglob("*") if p.is_file() and not p.name.startswith("."))
    if not (lineage / "dataset.cfg").is_file() or not files:
        raise ValueError("A complete local BUSCO lineage is required")
    batch = FreshDigestBatch()
    hashes = batch.read(files)
    source_hashes = batch.read([pair[phase] for pair in pairs for phase in phases(pair)])
    if protein_inputs is not None:
        batch.read([pair["protein_inputs"][phase][field]
                    for pair in pairs for phase in phases(pair) for field in ("protein_path", "audit_path")])
        for pair in pairs:
            for phase in phases(pair):
                _validate_admitted_input(pair["protein_inputs"][phase], source_hashes[str(pair[phase])],
                                         genetic_codes[pair["species"]], species=pair["species"], phase=phase)
    lineage_hash = hashlib.sha256(json.dumps({str(p.relative_to(lineage)): hashes[str(p)] for p in files}, sort_keys=True).encode()).hexdigest()
    version = busco_version()
    support = Path(__file__).resolve().parent
    contract = {"schema": 1, "busco_version": version, "lineage_sha256": lineage_hash,
                "lineage_path": str(lineage), "download_path": str(download_path),
                "mode": mode, "evalue": "1e-03", "limit": 20,
                "cpus_per_job": cpus,
                "tool_sha256": {tool: digest(shutil.which(tool)) for tool in ("busco", "metaeuk", "hmmsearch")},
                "implementation": digest(Path(__file__)), "wrapper_sha256": digest(support / "gg_busco.sh"),
                "hmmsearch_wrapper_sha256": digest(support / "gg_wrapper_bin/hmmsearch")}
    if mode == "proteins":
        import Bio
        import Bio.Seq
        from Bio.Data import CodonTable
        contract["translation"] = {"policy": PROTEIN_TRANSLATION_POLICY, "genetic_codes": genetic_codes,
                                   "biopython_version": Bio.__version__,
                                   "module_sha256": {"Bio.Seq": digest(Bio.Seq.__file__),
                                                     "Bio.Data.CodonTable": digest(CodonTable.__file__)}}
        if protein_inputs is not None:
            from refinement_busco_inputs import ADMITTED_PROTEIN_POLICY
            contract["translation"].update(input_kind="admitted", policy=ADMITTED_PROTEIN_POLICY)
    runner = run_one
    if reuse_report is not None or reuse_producer is not None:
        from functools import partial

        from refinement_busco_reuse import prepare_reuse
        reuse = prepare_reuse(reuse_report, reuse_producer, contract, Path(__file__))
        runner = partial(run_one, reuse=reuse)
    atomic_json(report / "contract.json", {"contract": contract, "pairs": pairs}, immutable=True)
    def one(pair):
        pre_rescue = runner(pair, "pre_rescue", report, contract, cpus) if "pre_rescue" in pair else None
        before = runner(pair, "before", report, contract, cpus)
        after = runner(pair, "after", report, contract, cpus)
        row = staged_result(pair, before, after, pre_rescue)
        print(json.dumps({"species": pair["species"], "delta_complete": row["delta_complete"]}), flush=True)
        return row
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        pending, rows = {}, []
        iterator = enumerate(pairs)

        def submit_available():
            while len(pending) < jobs:
                try:
                    index, pair = next(iterator)
                except StopIteration:
                    break
                rows.append(None)
                pending[pool.submit(one, pair)] = index

        submit_available()
        while pending:
            done, _ = wait(pending, return_when=FIRST_COMPLETED)
            # Inspect every completed result before admitting replacements.
            # On error the executor naturally drains all admitted species.
            for future in sorted(done, key=pending.get):
                index = pending.pop(future)
                rows[index] = future.result()
            submit_available()
    batch.check()
    atomic_json(report / "busco_comparison.json", {"contract": contract, "species": rows})
    with (report / "busco_comparison.tsv").open("w", newline="") as handle:
        columns = ("species", "refinement_status", "reason", "before_complete", "after_complete", "delta_complete", "delta_complete_pp", "delta_duplicated")
        writer = csv.DictWriter(handle, columns, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row[k] for k in columns if k not in ("before_complete", "after_complete")}
                            | {"before_complete": row["before_result"]["complete"], "after_complete": row["after_result"]["complete"]})
    if model_changes is not None:
        atomic_json(report / "model_change_summary.json", model_changes)
    plot_comparison(rows, report, model_changes)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="Refinement publication; optional with --plot-only to include model-change counts")
    parser.add_argument("--report", required=True, type=Path)
    parser.add_argument("--cds-dir", type=Path, help="All dataset species, including unrefined CDS-only species")
    parser.add_argument("--rescue-output", type=Path,
                        help="Original completed rescue publication for imported inputs; otherwise inferred from the refinement plan")
    parser.add_argument("--rescue-evidence-dir", type=Path,
                        help="Separate evidence audits at DIR/SPECIES/{receipt,evidence}.json; absent species are not assessed")
    parser.add_argument("--rescue-swissprot-dir", type=Path,
                        help="Verified candidate-only Swiss-Prot audit; default discovers the completed rescue's sibling .swissprot")
    parser.add_argument("--no-rescue-swissprot", action="store_true",
                        help="Explicitly omit the advisory audit; lower rescue bars remain Swiss-Prot not assessed")
    parser.add_argument("--swissprot-db-prefix", type=Path, help="Existing Swiss-Prot MMseqs2 prefix for a missing audit")
    parser.add_argument("--swissprot-metadata", type=Path, help="Matching Swiss-Prot annotation metadata")
    parser.add_argument("--swissprot-cache", type=Path, help="Verified per-protein search cache")
    parser.add_argument("--swissprot-memory-gb", type=int, default=8, help="Memory limit for the advisory search")
    parser.add_argument("--lineage", type=Path, help="Frozen local lineage directory")
    parser.add_argument("--download-path", type=Path)
    parser.add_argument("--plot-only", action="store_true", help="Validate and redraw an existing comparison using its original evaluation contract")
    parser.add_argument("--three-stage", action="store_true", help="Compare pre-rescue, rescued CDS and refined representatives under one BUSCO contract")
    parser.add_argument("--mode", choices=("transcriptome", "proteins"),
                        help="BUSCO assessment mode; default transcriptome")
    parser.add_argument("--genetic-codes", type=Path,
                        help="Explicit species/genetic_code TSV; native codes must agree with the frozen plan")
    parser.add_argument("--protein-input-policy", choices=("strict", "admitted"),
                        help="Strict frame-zero translation (default), or existing native protein admission")
    parser.add_argument("--reuse-report", type=Path, help="Completed admitted-protein BUSCO report for verified reuse")
    parser.add_argument("--reuse-producer", type=Path,
                        help="Exact report producer Python file bound to the previous computation contract")
    parser.add_argument("--cpus", type=int, default=4)
    parser.add_argument("--jobs", type=int, default=1, help="Total CPU budget = jobs times cpus")
    args = parser.parse_args()
    mode = args.mode or "transcriptome"
    if args.genetic_codes is not None and mode != "proteins":
        parser.error("--genetic-codes is used only with --mode proteins")
    policy = args.protein_input_policy or "strict"
    if policy != "strict" and mode != "proteins":
        parser.error("--protein-input-policy admitted requires --mode proteins")
    if bool(args.reuse_report) != bool(args.reuse_producer):
        parser.error("Supply both --reuse-report and --reuse-producer")
    if args.reuse_report and (mode != "proteins" or policy != "admitted"):
        parser.error("Previous-report reuse requires --mode proteins --protein-input-policy admitted")
    swiss_settings = (args.swissprot_db_prefix, args.swissprot_metadata, args.swissprot_cache)
    if any(swiss_settings) and not all(swiss_settings):
        parser.error("Supply all three Swiss-Prot DB, metadata and cache paths")
    if args.no_rescue_swissprot and (args.rescue_swissprot_dir or any(swiss_settings)):
        parser.error("--no-rescue-swissprot conflicts with Swiss-Prot audit/search inputs")
    if args.swissprot_memory_gb < 1:
        parser.error("Swiss-Prot memory must be positive")
    root = args.output.resolve() if args.output else None
    report = args.report.resolve()
    if root is not None and (root == report or root in report.parents or report in root.parents):
        parser.error("Report must be separate from the immutable refinement tree")
    if (args.rescue_output or args.rescue_evidence_dir or args.rescue_swissprot_dir or any(swiss_settings)) and not args.output:
        parser.error("Rescue support/evidence requires --output to bind it to the source annotation")
    if args.plot_only:
        if (args.lineage or args.download_path or args.cds_dir or args.mode or args.genetic_codes
                or args.protein_input_policy or args.reuse_report or args.reuse_producer):
            parser.error("--plot-only uses the saved evaluation; do not supply new inputs or lineage settings")
        render_existing(report, root, args.rescue_output,
                        args.rescue_evidence_dir, args.rescue_swissprot_dir, swissprot_options=args)
        return
    if not args.output or not args.lineage or not args.download_path:
        parser.error("--output, --lineage and --download-path are required for evaluation")
    if args.cpus < 1 or args.jobs < 1:
        parser.error("CPU and job counts must be positive")
    pairs = input_pairs(root, args.cds_dir)
    changes = collect_model_changes(root, pairs, args.rescue_output)
    if args.three_stage:
        add_pre_rescue_pairs(pairs, changes)
    collect_rescue_repeat_evidence(changes, args.rescue_evidence_dir)
    connect_rescue_swissprot(changes, args.rescue_swissprot_dir, report=report, options=args)
    codes = read_genetic_codes(pairs, root, args.genetic_codes) if mode == "proteins" else None
    protein_inputs = None
    if policy == "admitted":
        from refinement_busco_inputs import prepare_admitted_protein_inputs
        protein_inputs = prepare_admitted_protein_inputs(pairs, root, report / "admitted_inputs", codes)
    evaluate(pairs, report, args.lineage.resolve(), args.download_path.resolve(), args.cpus, args.jobs,
             model_changes=changes, mode=mode, genetic_codes=codes, protein_inputs=protein_inputs,
             reuse_report=args.reuse_report, reuse_producer=args.reuse_producer)


if __name__ == "__main__":
    main()
