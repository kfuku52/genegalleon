#!/usr/bin/env python3
"""Recover unannotated CDS models from sparse multi-species and self synteny.

Independent CLI. Input files and the first BUSCO/reference selection are frozen;
no orthogroup, inferred species tree, or family-loss calls are required.
"""
import argparse
import contextlib
import copy
import csv
import gzip
import hashlib
import importlib.metadata
import importlib.util
import inspect
import io
import json
import marshal
import math
import os
import re
import shutil
import stat
import subprocess
import sys
import tempfile
import zipfile
import zlib
from collections import OrderedDict, defaultdict, deque
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from dataclasses import dataclass
from itertools import chain
from pathlib import Path
from urllib.parse import quote, unquote

from Bio import Phylo
from Bio.Data import CodonTable
from Bio.Seq import Seq

try:
    import busco_reference_quality as busco_reference_implementation
    import gene_model_output_cleanup
    import protein_evidence as protein_policy
    import rescue_rrna
    import short_cds_policy as short_cds
    from busco_reference_quality import COMPARABLE_QUALITY, busco_quality, patristic_distances
    from cds_model_normalisation import CdsModelNormaliser, phase_conventions
    from fasta_sequence_store import exclusive_lock, fasta_records, open_text
    from filesystem_io import final_path, text_writer
    from gene_model_species_profiles import DEFAULT_MIN_INTRON, parameters_for, read_profiles
    from gff_attribute_syntax import validate_gff
    from input_generation_array_state import FreshDigestBatch, atomic_json, digest, digest_paths
    from model_protein_correspondence import reciprocal_matches
    from pairwise_synteny import prepare_genome, safe_token, write_tsv
    from refinement_receipt_snapshot import ReceiptChanged, ReceiptSnapshot
    from rescue_additional_candidates import nominate_genome_only_candidates, reassess_unanchored_models
    from rescue_anchor_admission import prepare_rescue_genome
    from rescue_boundary_revalidation import _alignment as complete_donor_alignment
    from rescue_boundary_revalidation import _phases as coding_phases
    from rescue_boundary_revalidation import revalidate_boundaries, validated_boundary_candidates
    from rescue_coding_paths import (
        OwnershipIndex,
        alignment_support,
        coding_shape,
        original_ownership,
        resolve_coding_paths,
    )
    from rescue_homology_policy import homology_problems
    from rescue_model_quality import model_quality
    from rescue_model_store import (
        export_legacy_models,
        frozen_model_store_key,
        iter_accepted_models,
        verified_legacy_shards,
        write_model_store,
    )
    from rescue_prediction_cache import (
        MINIPROT_MAX_SECONDARY,
        MINIPROT_OUTPUT_SCORE_RATIO,
        RAW_FIELDS,
        SEARCH_CONTRACT_FILE,
        freeze_screened_search,
        frozen_prediction_cache_key,
        genome_search_commands,
        prediction_search_contract,
        reuse_screened_search,
        verify_prediction_cache,
    )
    from rescue_prediction_cache import (
        stream_json_array as stream_json_array,
    )
    from rescue_raw_validation import GapCachedGenome, RawValidationMemo, span_gap_count
    from rescue_search_inputs import (
        LOCAL_RECORDS,
        export_inputs,
        genome_aliases,
        local_record,
        write_genome_records,
        write_record,
    )
    from rescue_search_inputs import (
        records as local_search_records,
    )
    from rescue_source_verification import RescueSourceBatch, freeze_sources, source_paths
    from rescue_source_verification import refresh_source_versions as refresh_source_versions
    from rescue_terminal_completion import complete_terminals
    from shared_namespace_lock import namespace_lock
    from species_labeling import assembly_only_species, species_label_for_input
    from stage_output_hashes import hash_outputs, hash_paths
except ImportError:
    from . import busco_reference_quality as busco_reference_implementation
    from . import gene_model_output_cleanup, rescue_rrna
    from . import protein_evidence as protein_policy
    from . import short_cds_policy as short_cds
    from .busco_reference_quality import COMPARABLE_QUALITY, busco_quality, patristic_distances
    from .cds_model_normalisation import CdsModelNormaliser, phase_conventions
    from .fasta_sequence_store import exclusive_lock, fasta_records, open_text
    from .filesystem_io import final_path, text_writer
    from .gene_model_species_profiles import DEFAULT_MIN_INTRON, parameters_for, read_profiles
    from .gff_attribute_syntax import validate_gff
    from .input_generation_array_state import FreshDigestBatch, atomic_json, digest, digest_paths
    from .model_protein_correspondence import reciprocal_matches
    from .pairwise_synteny import prepare_genome, safe_token, write_tsv
    from .refinement_receipt_snapshot import ReceiptChanged, ReceiptSnapshot
    from .rescue_additional_candidates import nominate_genome_only_candidates, reassess_unanchored_models
    from .rescue_anchor_admission import prepare_rescue_genome
    from .rescue_boundary_revalidation import _alignment as complete_donor_alignment
    from .rescue_boundary_revalidation import _phases as coding_phases
    from .rescue_boundary_revalidation import revalidate_boundaries, validated_boundary_candidates
    from .rescue_coding_paths import (
        OwnershipIndex,
        alignment_support,
        coding_shape,
        original_ownership,
        resolve_coding_paths,
    )
    from .rescue_homology_policy import homology_problems
    from .rescue_model_quality import model_quality
    from .rescue_model_store import (
        export_legacy_models,
        frozen_model_store_key,
        iter_accepted_models,
        verified_legacy_shards,
        write_model_store,
    )
    from .rescue_prediction_cache import (
        MINIPROT_MAX_SECONDARY,
        MINIPROT_OUTPUT_SCORE_RATIO,
        RAW_FIELDS,
        SEARCH_CONTRACT_FILE,
        freeze_screened_search,
        frozen_prediction_cache_key,
        genome_search_commands,
        prediction_search_contract,
        reuse_screened_search,
        verify_prediction_cache,
    )
    from .rescue_prediction_cache import (
        stream_json_array as stream_json_array,
    )
    from .rescue_raw_validation import GapCachedGenome, RawValidationMemo, span_gap_count
    from .rescue_search_inputs import (
        LOCAL_RECORDS,
        export_inputs,
        genome_aliases,
        local_record,
        write_genome_records,
        write_record,
    )
    from .rescue_search_inputs import (
        records as local_search_records,
    )
    from .rescue_source_verification import RescueSourceBatch, freeze_sources, source_paths
    from .rescue_source_verification import refresh_source_versions as refresh_source_versions
    from .rescue_terminal_completion import complete_terminals
    from .shared_namespace_lock import namespace_lock
    from .species_labeling import assembly_only_species, species_label_for_input
    from .stage_output_hashes import hash_outputs, hash_paths

SCHEMA = 1
INTERVAL_ARCHIVE = "intervals.zip"
_STANDARD_STOP = re.compile(r"T(?:AA|AG|GA)")
PARAMETERS = ("common_references", "nearest_references", "minimum_busco", "cscore",
              "min_anchors", "distance", "diagonal_bound", "max_interval", "padding",
              "minimum_coverage", "minimum_identity", "max_intron", "genome_fallback",
              "minimum_broad_coverage", "minimum_lower_coverage_identity",
              "max_genome_queries", "unanchored_min_species", "terminal_max_extension",
              "terminal_max_unaligned_c_overhang", "min_cds_nt")


try:
    import rescue_architecture
    import rescue_diagnostics
except ImportError:
    from . import rescue_architecture, rescue_diagnostics


def run(command, directory, label, stdout=None):
    command = [str(x) for x in command]
    logs = directory / "logs"
    logs.mkdir(exist_ok=True)
    (logs / (label + ".command.json")).write_text(json.dumps(command) + "\n")
    with (logs / (label + ".log")).open("w") as log:
        with Path(stdout).open("w") if stdout else (logs / (label + ".stdout")).open("w") as out:
            result = subprocess.run(command, cwd=directory, stdout=out, stderr=log, check=False,
                                    env={**os.environ, "MPLBACKEND": "Agg"})
    if result.returncode:
        raise RuntimeError(f"{label} failed ({result.returncode}): {logs / (label + '.log')}")


def table(path):
    with open_text(Path(path), newline='') as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def package_source_hashes(name):
    """Bind support modules and compiled extensions, including editable sources."""
    spec = importlib.util.find_spec(name)
    hashes = {}
    for index, location in enumerate(spec.submodule_search_locations):
        root = Path(location)
        for path in sorted(root.rglob("*")):
            if path.is_file() and path.suffix in {".py", ".so", ".pyd"}:
                hashes[f"{name}.files/{index}/{path.relative_to(root)}"] = digest(path)
    if not hashes:
        raise ValueError("No comparison package implementation found: " + name)
    return hashes


def identities():
    versions = {name: importlib.metadata.version(name) for name in
                ("nwkit", "locuskit", "jcvi", "biopython", "pysam", "numpy", "natsort", "more-itertools")}
    versions["python"] = sys.version
    for tool, arg in (("miniprot", "--version"), ("diamond", "version"), ("lastal", "--version"), ("lastdb", "--version")):
        versions[tool] = subprocess.check_output([tool, arg], text=True).strip()
        versions[tool + "_sha256"] = digest(shutil.which(tool))
    # Editable upstream sources can change without changing their version.
    modules = ("nwkit.sample", "kffractbias.io", "kffractbias.selfscan", "kffractbias.selfevidence", "jcvi.compara.catalog",
               "jcvi.compara.synteny", "jcvi.compara.blastfilter", "jcvi.apps.align")
    versions["source_hashes"] = {name: digest(importlib.util.find_spec(name).origin) for name in modules}
    attribute_syntax = sys.modules[validate_gff.__module__]
    versions["source_hashes"][attribute_syntax.__name__] = digest(attribute_syntax.__file__)
    for package in ("locuskit", "kffractbias", "jcvi"):
        versions["source_hashes"].update(package_source_hashes(package))
    versions["implementation"] = digest(__file__)
    versions["short_cds_implementation"] = {name: digest(Path(__file__).with_name(name))
                                             for name in ("short_cds_policy.py", "short_cds_gff.py")}
    versions["source_verification_implementation"] = digest(Path(__file__).with_name("rescue_source_verification.py"))
    versions["annevo_candidate_implementation"] = digest(Path(__file__).with_name("annevo_gene_models.py"))
    versions["annevo_alignment_implementation"] = digest(Path(__file__).with_name("gene_model_selection.py"))
    versions["oriongeno_candidate_implementation"] = digest(Path(__file__).with_name("oriongeno_runtime.py"))
    versions["oriongeno_profiles_implementation"] = digest(Path(__file__).with_name("oriongeno_model_profiles.py"))
    versions["native_genomewide_implementation"] = digest(Path(__file__).with_name("rescue_native_genomewide.py"))
    versions["native_protein_scoring_implementation"] = digest(Path(__file__).with_name("rescue_protein_scoring.py"))
    versions["native_protein_alignment_implementation"] = digest(Path(__file__).with_name("rescue_alignment_kernel.py"))
    versions["native_protein_alignment_source"] = digest(Path(__file__).with_name("rescue_protein_alignment.cpp"))
    versions["genomewide_reuse_implementation"] = digest(Path(__file__).with_name("rescue_native_genomewide_reuse.py"))
    versions["transcript_utr_implementation"] = digest(Path(__file__).with_name("transcript_utrs.py"))
    versions["annevo_genome_identity_implementation"] = digest(Path(__file__).with_name("genome_sequence_identity.py"))
    from Bio.Align import _pairwisealigner
    versions['annevo_pairwise_aligner_sha256'] = digest(_pairwisealigner.__file__)
    versions["prediction_search_contract"] = prediction_search_contract()
    # Replay also binds the compatibility module in the archived checkout.
    versions["model_protein_correspondence"] = digest(Path(__file__).with_name("model_protein_correspondence.py"))
    versions["attribute_syntax_implementation"] = digest(Path(__file__).with_name("gff_attribute_syntax.py"))
    versions["ownership_attribute_parser_implementation"] = digest(Path(__file__).with_name("format_species_annotation") / "common.py")
    versions["mapping_implementation"] = digest(sys.modules[prepare_genome.__module__].__file__)
    versions["anchor_admission_implementation"] = digest(sys.modules[prepare_rescue_genome.__module__].__file__)
    versions["cds_normalisation_implementation"] = digest(sys.modules[CdsModelNormaliser.__module__].__file__)
    versions["reader_implementation"] = digest(sys.modules[fasta_records.__module__].__file__)
    versions["state_implementation"] = digest(sys.modules[atomic_json.__module__].__file__)
    versions["busco_quality_implementation"] = digest(busco_reference_implementation.__file__)
    versions["quality_implementation"] = digest(sys.modules[model_quality.__module__].__file__)
    versions["species_profiles_implementation"] = digest(sys.modules[read_profiles.__module__].__file__)
    versions["genome_index_implementation"] = digest(Path(__file__).with_name("gene_model_catalog.py"))
    versions["output_hashes_implementation"] = digest(sys.modules[hash_outputs.__module__].__file__)
    versions["comparison_copy_proof_implementation"] = digest(Path(__file__).with_name("refinement_receipt_snapshot.py"))
    versions["search_inputs_implementation"] = digest(sys.modules[local_record.__module__].__file__)
    versions["model_store_implementation"] = digest(sys.modules[write_model_store.__module__].__file__)
    versions["raw_validation_implementation"] = digest(sys.modules[RawValidationMemo.__module__].__file__)
    versions["architecture_implementation"] = digest(rescue_architecture.__file__)
    versions["rescue_diagnostics_implementation"] = digest(Path(rescue_diagnostics.__file__))
    versions["rescue_checkpoint_storage_implementation"] = digest(Path(__file__).with_name("rescue_checkpoint_storage.py"))
    versions["supervised_pool_implementation"] = digest(Path(__file__).with_name("supervised_pool.py"))
    versions["cached_validation_implementation"] = digest(Path(__file__).with_name("rescue_cached_validation.py"))
    for module in ('rescue_admission_replay', 'rescue_model_store_patch'):
        versions[('admission_replay' if module == 'rescue_admission_replay' else 'admission_patch')
                 + '_implementation'] = digest(Path(__file__).with_name(module + '.py'))
    for name, module in (("resolve_coding_paths", "rescue_coding_paths"),
                         ("protein_path_support", "rescue_path_compatibility"),
                         ("homology_problems", "rescue_homology_policy"),
                         ("complete_terminals", "rescue_terminal_completion"),
                         ("revalidate_boundaries", "rescue_boundary_revalidation"),
                         ("nominate_genome_only_candidates", "rescue_additional_candidates"),
                         ("verify_prediction_cache", "rescue_prediction_cache")):
        versions[name + "_implementation"] = digest(Path(__file__).with_name(module + ".py"))
    return versions


def guide_evidence(path, tree_path, expected_inputs=None, nearest_references=None):
    """Read and freeze the guide's exact inputs, outputs and panel diagnostics."""
    raw = path.read_bytes()
    payload = json.loads(raw)
    request = payload.get("request", {})
    if request.get("schema") != SCHEMA:
        raise ValueError("Invalid BUSCO guide receipt schema")
    files = payload.get("files", {})
    if (not isinstance(files, dict) or not {"guide_tree.nwk", "stability.json", "markers.json"} <= set(files)
            or any(Path(p).name != p for p in files) or (path.parent / "guide_tree.nwk").resolve() != tree_path.resolve()):
        raise ValueError("Invalid BUSCO guide receipt/tree path")
    sources = payload.get("request", {}).get("files", {})
    expected = {str(path.parent / p): h for p, h in files.items()}
    expected.update(sources)
    if digest_paths(expected) != expected or digest(path) != hashlib.sha256(raw).hexdigest():
        raise ValueError("Frozen BUSCO guide inputs/outputs changed")
    if expected_inputs is not None:
        guide_sources = payload["request"].get("sources", {})
        if set(guide_sources) != set(expected_inputs):
            raise ValueError("BUSCO guide species cohort differs from rescue; rebuild the guide for these species")
        for name, hashes in expected_inputs.items():
            source = guide_sources.get(name, {})
            if tuple(sources.get(source.get(key)) for key in ("cds", "short")) != hashes:
                raise ValueError("BUSCO guide does not use the rescue CDS/BUSCO inputs: " + name)
    stability = json.loads((path.parent / "stability.json").read_text())
    names = set(payload["request"].get("sources", {}))
    count = request.get("parameters", {}).get("nearest")
    if type(count) is not int or count < 0 or (nearest_references is not None and count != nearest_references):
        raise ValueError("BUSCO guide nearest-reference count differs from rescue; rebuild the guide with this count")
    count = min(count, len(names)-1)
    if not isinstance(stability, dict) or set(stability) != names:
        raise ValueError("Invalid BUSCO guide stability species")
    for name, evidence in stability.items():
        if not isinstance(evidence, dict):
            raise ValueError("Invalid BUSCO guide stability evidence: " + name)
        panels = [evidence.get(key) for key in ("nearest", "panel_0", "panel_1")]
        if (any(not isinstance(panel, list) or len(panel) != count
                or any(not isinstance(value, str) for value in panel) or len(panel) != len(set(panel))
                or not set(panel) <= names - {name} for panel in panels)
                or evidence.get("stable") is not (set(panels[0]) == set(panels[1]) == set(panels[2]))):
            raise ValueError("Invalid BUSCO guide stability evidence: " + name)
    expected[str(path.resolve())] = hashlib.sha256(raw).hexdigest()
    return expected, stability


def build_plan(args):
    root = args.output.resolve()
    gene_model_output_cleanup.check_writable(root)
    screen = rescue_rrna.configure(root, args)
    root.mkdir(parents=True, exist_ok=True)
    with exclusive_lock(root / ".plan.lock"):
        if (args.max_genome_queries < 0 or args.unanchored_min_species < 1
                or args.terminal_max_extension < 1):
            raise ValueError("Invalid bounded genome-search or terminal-completion parameters")
        fasta_suffixes = (".fa", ".fas", ".fasta", ".fna")
        species = sorted({label for p in args.cds_dir.iterdir()
                          if p.is_file() and (label := species_label_for_input(p.name, fasta_suffixes)) is not None})
        excluded = assembly_only_species(getattr(args, 'transcriptome_assembly_dir', None),
                                         args.gff_dir, args.genome_dir)
        species = [name for name in species if name not in excluded]
        if not species:
            raise ValueError("No CDS species found")
        targets = species
        donor_root = getattr(args, "donor_plan", None)
        donor_plan = None
        if donor_root is not None:
            donor_root = donor_root.resolve(strict=True)
            if root == donor_root or root.is_relative_to(donor_root) or donor_root.is_relative_to(root):
                raise ValueError("Use separate output roots for the frozen donor pool and its targets")
            donor_plan = load(donor_root, inspect_only=True)
            if donor_plan["request"].get("rrna") != screen:
                raise ValueError("Use the same rRNA reference and software for the donor and target plans")
            donor_tools = donor_plan["request"]["tools"]
            current_tools = identities()
            if donor_tools != current_tools:
                changed = sorted(name for name in donor_tools.keys() | current_tools.keys()
                                 if name not in donor_tools or name not in current_tools
                                 or donor_tools[name] != current_tools[name])
                raise ValueError("Fixed donor panel tools changed (" + ", ".join(changed)
                                 + "); prepare a new donor panel with the same source inputs")
            if donor_plan["request"].get("fixed_donor_pool"):
                raise ValueError("A target-only plan cannot define the donor pool")
            species = sorted(set(targets) | set(donor_plan["species"]))
        tree_bytes = args.tree.read_bytes()
        tree = Phylo.read(io.StringIO(tree_bytes.decode("utf-8")), "newick")
        names = [tip.name for tip in tree.get_terminals()]
        if len(names) != len(set(names)) or not set(species) <= set(names):
            raise ValueError("Tree leaves must be unique and contain every CDS species")
        for clade in tree.find_clades():
            if clade.branch_length is not None and (not math.isfinite(clade.branch_length) or clade.branch_length < 0):
                raise ValueError("Tree branch lengths must be finite and nonnegative")
        topology_only = not any((c.branch_length or 0) > 0 for c in tree.find_clades() if c is not tree.root)
        if not topology_only and any(c.branch_length is None for c in tree.find_clades() if c is not tree.root):
            raise ValueError("Partial branch lengths: provide lengths on every non-root edge or a topology-only tree")
        if topology_only:
            for clade in tree.find_clades():
                clade.branch_length = 1.0 if clade is not tree.root else 0.0
        for name in set(names) - set(species):
            tree.prune(name)
        codes = {}
        code_hash = None
        if args.genetic_codes:
            code_hash = digest(args.genetic_codes)
            with args.genetic_codes.open(newline="") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                if len(reader.fieldnames or ()) != 2 or set(reader.fieldnames or ()) != {"species", "genetic_code"}:
                    raise ValueError("Genetic-code table requires species and genetic_code columns")
                rows = list(reader)
            for row in rows:
                if None in row or any(value is None or not value.strip() for value in row.values()):
                    raise ValueError("Invalid genetic-code table row")
                row = {k: v.strip() for k, v in row.items()}
                if row["species"] in codes:
                    raise ValueError("Duplicate genetic-code species")
                codes[row["species"]] = int(row["genetic_code"])
                if codes[row["species"]] not in CodonTable.unambiguous_dna_by_id:
                    raise ValueError("Unknown genetic code: " + row["species"])
        sources = copy.deepcopy(donor_plan["request"]["sources"]) if donor_plan else {}
        for name in targets:
            safe_token(name, "species")
            def discover(directory, suffixes, name=name):
                matches = [p for p in directory.iterdir()
                           if p.is_file() and species_label_for_input(p.name, suffixes) == name]
                if len(matches) != 1:
                    raise ValueError(f"Expected one {name} source in {directory}, found {len(matches)}")
                return str(matches[0].resolve())
            cds = discover(args.cds_dir, fasta_suffixes)
            gff = discover(args.gff_dir, (".gff", ".gff3"))
            validate_gff(gff)
            genome = discover(args.genome_dir, fasta_suffixes)
            busco = discover(args.busco_dir, (".busco.short.txt",))
            code = codes.get(name, args.genetic_code)
            if code not in CodonTable.unambiguous_dna_by_id:
                raise ValueError(f"Unknown genetic code for {name}")
            source = {"species": name, "fasta": cds, "gff": gff, "genome": genome,
                      "busco": busco, "quality": busco_quality(busco), "mode": "cds",
                      "feature": args.feature, "attribute": args.attribute, "genetic_code": code}
            if name in sources and sources[name] != source:
                raise ValueError("A target in the fixed panel must use the same source inputs and settings: " + name)
            sources[name] = source
        comparable = {tuple(s["quality"][k] for k in COMPARABLE_QUALITY) for s in sources.values()}
        if len(comparable) != 1:
            raise ValueError("Reference BUSCO scores must use the same lineage, version, mode, dataset date and marker count")
        eligible = {n for n, s in sources.items() if s["quality"]["complete_pct"] >= args.minimum_busco}
        if len(eligible) < args.common_references:
            raise ValueError(f"Need {args.common_references} eligible common references; found {len(eligible)}")
        if args.gemoma_jar and any(s["genetic_code"] != 1 for s in sources.values()):
            raise ValueError("Optional GeMoMa refinement currently requires genetic code 1")
        files = [str(args.tree.resolve())] + [s[k] for s in sources.values() for k in ("fasta", "gff", "genome", "busco")]
        if args.genetic_codes:
            files.append(str(args.genetic_codes.resolve()))
        params = {key: getattr(args, key) for key in PARAMETERS}
        params.update(short_cds.freeze(params["min_cds_nt"], getattr(args, "short_cds_exceptions", None)))
        profiles_path = getattr(args, "species_profiles", None)
        profiles = read_profiles(profiles_path, sources)
        if profiles_path:
            files.append(str(profiles_path.resolve()))
        genomic_paths = source_paths({"sources": sources})
        file_hashes, source_versions = freeze_sources(genomic_paths, other_paths=files)
        request = {"schema": SCHEMA, "sources": sources, "files": file_hashes, "parameters": params,
                   "species_profiles": profiles,
                   "tools": current_tools if donor_plan is not None else identities(), "tree_metric": "unit_edges" if topology_only else "patristic_distance",
                   "gemoma_jar": str(args.gemoma_jar.resolve()) if args.gemoma_jar else None,
                   "gemoma_java": None}
        if exceptions := params.get("short_cds_exceptions"):
            short_cds.verify(params)
            request["files"][exceptions["path"]] = exceptions["sha256"]
        if donor_plan:
            prior = donor_plan["request"]
            names = donor_plan["species"]
            refs = donor_plan["common_references"]
            if len(refs) != args.common_references or not set(refs) <= eligible:
                raise ValueError("Frozen common references differ from requested reference settings")
            path = str(donor_root / "plan.json")
            request["files"][path] = plan_digest(donor_root, donor_plan)
            for name in names:
                for role in ("fasta", "gff", "genome", "busco"):
                    path = sources[name][role]
                    require_same_key(prior["files"][path], request["files"][path])
            request["fixed_donor_pool"] = {"root": str(donor_root), "species": names,
                                           "plan_sha256": request["files"][str(donor_root / "plan.json")]}
            donor_receipts = {}
            with ReceiptSnapshot(verified) as proof:
                for name in names:
                    key = {"plan": request["fixed_donor_pool"]["plan_sha256"], "species": name}
                    directory = donor_root / "prepared" / name
                    path = directory / "receipt.json"
                    if not verified_dependency(proof, directory, key):
                        raise ValueError("Frozen donor preparation is missing or corrupt: " + name)
                    if screen:
                        rescue_rrna.check_panel(directory, screen)
                    donor_receipts[name] = digest(path)
                    proof.check({path: donor_receipts[name]})
            request["fixed_donor_pool"]["prepared_receipts"] = donor_receipts
        storage_format = getattr(args, "model_storage", "compact")
        request["output_storage"] = {"format": storage_format,
                                     "retain_search_inputs": bool(getattr(args, "retain_search_inputs", False)),
                                     "diagnostics": getattr(args, "diagnostics", None) or (
                                         "summary" if storage_format == "compact" else "legacy")}
        repair_targets = getattr(args, "model_repair_targets", None)
        if repair_targets:
            repair_targets = repair_targets.resolve()
            before = digest(repair_targets)
            request["model_repair_targets"] = {"path": str(repair_targets),
                                               "by_species": read_model_repair_targets(repair_targets, sources)}
            if digest(repair_targets) != before:
                raise ValueError("Model repair targets changed during planning")
            request["files"][str(repair_targets)] = before
        prediction_cache = getattr(args, "prediction_cache", None)
        if prediction_cache and screen:
            request["screened_search_cache"] = freeze_screened_search(prediction_cache, targets, root)
        elif prediction_cache:
            request["prediction_cache"] = frozen_prediction_cache_key(prediction_cache, targets)
            cache = request["prediction_cache"]
            raw = (Path(cache["root"]) / "plan.json").read_bytes()
            require_same_key(cache["plan_sha256"], hashlib.sha256(raw).hexdigest())
            if json.loads(raw).get("request", {}).get("rrna"):
                raise ValueError("Cannot use a screened prediction cache to plan unscreened rescue")
        prediction_sources = {name: sources[name] for name in targets}
        if getattr(args, "oriongeno_inputs", None):
            import annevo_gene_models
            request["oriongeno"] = annevo_gene_models.freeze_inputs(args.oriongeno_inputs, prediction_sources, engine='oriongeno')
            request["files"].update(request["oriongeno"]["files"])
        if getattr(args, 'oriongeno_genomewide', False):
            if not request.get('oriongeno'):
                raise ValueError('Genomewide rescue requires --oriongeno-inputs')
            from rescue_native_genomewide import CONTRACT
            request['oriongeno_genomewide'] = CONTRACT
        if getattr(args, 'oriongeno_without_donor', False):
            import rescue_oriongeno_admission
            if not request.get('oriongeno'):
                raise ValueError('--oriongeno-without-donor requires --oriongeno-inputs')
            request[rescue_oriongeno_admission.BASIS] = rescue_oriongeno_admission.contract()
        if getattr(args, "annevo_inputs", None):
            import annevo_gene_models
            request["annevo"] = annevo_gene_models.freeze_inputs(args.annevo_inputs, prediction_sources)
            request["files"].update(request["annevo"]["files"])
        guide_stability = None
        if getattr(args, "guide_tree_receipt", None):
            if topology_only:
                raise ValueError("A BUSCO k-mer guide must have informative branch lengths")
            guide_files, guide_stability = guide_evidence(
                args.guide_tree_receipt.resolve(), args.tree,
                {n: (request["files"][sources[n]["fasta"]], request["files"][sources[n]["busco"]]) for n in species},
                nearest_references=args.nearest_references)
            if not set(species) <= set(guide_stability):
                raise ValueError("BUSCO guide diagnostics lack rescue species")
            request["files"].update(guide_files)
            request["guide_tree_receipt"] = str(args.guide_tree_receipt.resolve())
        if request["files"][str(args.tree.resolve())] != hashlib.sha256(tree_bytes).hexdigest():
            raise ValueError("Initial tree changed during planning")
        if args.genetic_codes and request["files"][str(args.genetic_codes.resolve())] != code_hash:
            raise ValueError("Genetic-code table changed during planning")
        if any(busco_quality(s["busco"]) != s["quality"] for s in sources.values()):
            raise ValueError("BUSCO quality changed during planning")
        if args.gemoma_jar:
            request["files"][request["gemoma_jar"]] = digest(args.gemoma_jar)
            executable = shutil.which(args.gemoma_java)
            if not executable:
                raise ValueError("GeMoMa Java executable not found: " + args.gemoma_java)
            request["gemoma_java"] = str(Path(executable).resolve())
            request["files"][request["gemoma_java"]] = digest(request["gemoma_java"])
            request["gemoma_java_version"] = subprocess.check_output(
                [request["gemoma_java"], "-version"], stderr=subprocess.STDOUT, text=True).strip()
        if getattr(args, 'protein_evidence', None):
            spec = protein_policy.freeze(args.protein_evidence, root)
            request['protein_decision'] = spec
            request['files'][spec['file']] = spec['digest']
        if screen:
            request["rrna"] = screen
            request["files"][screen["file"]] = screen["digest"]
            rescue_rrna.separate(root, request["files"])
            rescue_rrna.validate(request)
        path = root / "plan.json"
        if path.exists():
            old = json.loads(path.read_text())
            if old["request"] != request:
                raise ValueError("Frozen plan differs from current inputs/settings/tools. Use a new output directory.")
            return old
        with tempfile.TemporaryDirectory(prefix=".selection-", dir=root) as scratch:
            tmp = Path(scratch)
            Phylo.write(tree, tmp / "selection.nwk", "newick", format_branch_length="%1.17g")
            write_tsv(tmp / "quality.tsv", ("leaf_name", "busco_complete_pct"),
                      [(n, sources[n]["quality"]["complete_pct"]) for n in species])
            if donor_plan:
                donor_tree = copy.deepcopy(tree)
                for name in set(species) - set(refs):
                    donor_tree.prune(name)
                Phylo.write(donor_tree, tmp / "references.nwk", "newick", format_branch_length="%1.17g")
                write_tsv(tmp / "references.tsv", ("leaf_name",), [(n,) for n in refs])
            else:
                run(["nwkit", "sample", "--infile", tmp / "selection.nwk", "--outfile", tmp / "references.nwk",
                 "--n", args.common_references, "--method", "max-pd", "--trait", tmp / "quality.tsv",
                 "--filter", f"busco_complete_pct:ge:{args.minimum_busco}", "--rank", "busco_complete_pct:desc",
                 "--report", tmp / "references.tsv"], tmp, "select")
                refs = [row["leaf_name"] for row in table(tmp / "references.tsv")]
            if len(refs) != args.common_references or len(set(refs)) != len(refs) or not set(refs) <= eligible:
                raise ValueError("NWKIT did not select the requested eligible reference set")
            distances = patristic_distances(tree)
            donor_names = set(donor_plan["species"] if donor_plan else species)
            neighbors = {n: sorted((m for m in donor_names if m != n),
                                   key=lambda m: (distances[n][m], -sources[m]["quality"]["complete_pct"], m))[:args.nearest_references]
                         for n in targets}
            if guide_stability:
                # Retain alternative supported neighbourhoods within a bounded
                # extra budget; marker-panel agreement is not a bootstrap value.
                for name in targets:
                    evidence = guide_stability[name]
                    if not evidence["stable"]:
                        alternatives = (set(evidence["panel_0"]) | set(evidence["panel_1"])) & donor_names - {name}
                        ordered = sorted(alternatives - set(neighbors[name]),
                                         key=lambda m: (distances[name][m], -sources[m]["quality"]["complete_pct"], m))
                        neighbors[name] += ordered[:args.nearest_references]
            donors = {n: sorted((donor_names if donor_plan else set(refs) | set(neighbors[n])) - {n}) for n in targets}
            for name, rows in request.get("model_repair_targets", {}).get("by_species", {}).items():
                if name not in donors or any(row["donor"] not in donors[name] for row in rows):
                    raise ValueError("Model repair targets require selected donor species for: " + name)
            pairs = sorted({tuple(sorted((n, m))) for n in targets for m in donors[n]})
            jobs = [{"a": a, "b": b, "kind": "pair"} for a, b in pairs]
            jobs += [{"a": n, "b": n, "kind": "self"} for n in targets]
            plan = {"request": request, "common_references": refs, "nearest_references": neighbors,
                    "donors": donors, "species": targets,
                    "synteny_jobs": [{**job, "index": i, "id": f"comparison_{i:06d}"} for i, job in enumerate(jobs, 1)]}
            if guide_stability:
                plan["guide_tree_stability"] = {n: guide_stability[n] for n in targets}
            if source_versions:
                plan["source_versions"] = source_versions
            if guide_stability and RescueSourceBatch(plan).read(request["files"]) != request["files"]:
                raise ValueError("Guide evidence changed during reference selection")
            for file in ("selection.nwk", "quality.tsv", "references.nwk", "references.tsv"):
                shutil.copyfile(tmp / file, root / file)
            atomic_json(path, plan, immutable=True)
            gene_model_output_cleanup.begin(root, "rescue")
        return plan


def load(root, *, inspect_only=False):
    plan = json.loads((root / "plan.json").read_text())
    rescue_rrna.validate(plan["request"])
    if "rrna" in plan["request"]:
        rescue_rrna.separate(root, plan["request"]["files"])
    if (plan["request"]["schema"] != SCHEMA
            or (not inspect_only and plan["request"]["tools"] != identities())):
        raise ValueError("Rescue schema/tools changed; use a new output directory")
    if not inspect_only:
        short_cds.verify(plan["request"].get("parameters", {}))
    plan_digest(root, plan)
    donor_pool = plan["request"].get("fixed_donor_pool")
    if donor_pool and digest(Path(donor_pool["root"]) / "plan.json") != donor_pool["plan_sha256"]:
        raise ValueError("Frozen donor plan changed")
    if plan["request"].get("guide_tree_receipt"):
        path = Path(plan["request"]["guide_tree_receipt"])
        if digest(path) != plan["request"]["files"][str(path)]:
            raise ValueError("Frozen BUSCO guide receipt changed")
    verify_model_repair_targets(plan)
    return plan


def plan_digest(root, plan, *, verification=None):
    """Refuse to stamp a stale in-memory plan with the current file's hash."""
    path = root / "plan.json"
    raw = path.read_bytes()
    result = hashlib.sha256(raw).hexdigest()
    if json.loads(raw) != plan:
        raise ValueError("Frozen rescue plan changed during execution")
    current = digest(path) if verification is None else verification.read([path])[str(path)]
    if current != result:
        raise ValueError("Frozen rescue plan changed during execution")
    return result


def verify_sources(plan, names, keys, *, verification=None):
    rescue_rrna.validate(plan["request"])
    paths = [plan["request"]["sources"][n][k] for n in names for k in keys]
    current = (verification if verification is not None else RescueSourceBatch(plan)).read(paths)
    if any(plan["request"]["files"][p] != value for p, value in current.items()):
        raise ValueError("Frozen rescue input changed")
    for engine in ('annevo', 'oriongeno'):
        if plan['request'].get(engine):
            import annevo_gene_models
            if verification is None:
                annevo_gene_models.verify_inputs(plan['request'][engine], names)
            else:
                annevo_gene_models.verify_inputs(plan['request'][engine], names, verification=verification)


def verified(directory, key, hash_workers=1):
    try:
        receipt = json.loads((directory / "receipt.json").read_text())
        if not (isinstance(receipt, dict) and receipt.get("key") == key
                and isinstance(receipt.get("files"), dict) and bool(receipt["files"])
                and all(isinstance(p, str) and isinstance(value, str)
                        for p, value in receipt["files"].items())):
            return False
        with verified_legacy_shards(directory, receipt["files"]) as archived:
            files = {name: sha for name, sha in receipt["files"].items() if name not in archived}
            # digest fences physical files; ZIP members use the same receipt hashes.
            paths = (directory / name for name in files)
            return hash_paths(directory, paths, workers=hash_workers, hash_function=digest) == files
    except (OSError, ValueError):
        return False


def verified_dependency(snapshot, directory, key):
    """Retain one fresh stage proof within the caller's immutable command scope."""
    path = Path(directory) / 'receipt.json'
    try:
        raw = path.read_bytes()
        if json.loads(raw).get('key') != key:
            return False
        snapshot.verify({str(path): hashlib.sha256(raw).hexdigest()})
        return True
    except (OSError, ValueError, AttributeError):
        return False


def require_same_key(expected, current):
    if expected != current:
        raise ValueError("Stage dependencies changed during execution; retry after they are complete")


def recover_publication(dest, journal, token):
    """Recover a replacement interrupted by SIGKILL, under the job's lock."""
    if not journal.exists():
        return
    state = json.loads(journal.read_text())
    if (not isinstance(state, dict) or set(state) != {"destination", "backup", "temporary", "key"}
            or state["destination"] != dest.name):
        raise ValueError("Invalid publication journal: " + str(journal))
    paths = {}
    for key, prefix in (("backup", ".previous-"), ("temporary", ".working-")):
        name = state[key]
        if not isinstance(name, str) or Path(name).name != name or not name.startswith(prefix + token + "-"):
            raise ValueError("Unsafe publication journal path: " + str(journal))
        paths[key] = dest.parent / name
        if paths[key].is_symlink():
            raise ValueError("Publication directory must not be a symlink: " + str(paths[key]))
    backup, temporary = paths["backup"], paths["temporary"]
    if backup.exists():
        if dest.exists():
            if verified(dest, state["key"]):
                shutil.rmtree(backup)
            else:
                quarantine = Path(tempfile.mkdtemp(prefix=".interrupted-", dir=dest.parent))
                quarantine.rmdir()
                dest.rename(quarantine)
                backup.rename(dest)
        else:
            backup.rename(dest)
    if temporary.exists():
        failed = dest.parent / (dest.name + ".failed")
        if failed.exists():
            shutil.rmtree(failed)
        temporary.rename(failed)
    journal.unlink()


def stage(root, relative, key, builder, guard=None, hash_workers=1, publication_guard=None, reuse=None, verify=None,
          *, shared_cache=False):
    """Publish only complete jobs; retain their diagnostics after failed attempts."""
    if not shared_cache:
        gene_model_output_cleanup.check_writable(root)
    dest = root / relative
    dest.parent.mkdir(parents=True, exist_ok=True)
    lock = root / ".locks" / (str(relative).replace("/", "__") + ".lock")
    lock.parent.mkdir(exist_ok=True)
    journal = lock.with_suffix(".publish.json")
    token = hashlib.sha256(str(relative).encode()).hexdigest()[:12]
    # A shared cache can have writers on different nodes even when their
    # advisory file locks are client-local (for example on Lustre).
    ownership = namespace_lock(lock, exclusive=True, timeout=86400) if shared_cache else exclusive_lock(lock)
    with ownership:
        recover_publication(dest, journal, token)
        if guard:
            guard()
        valid = verify(dest, key) if verify is not None else verified(dest, key, hash_workers=hash_workers)
        if valid and (reuse is None or reuse(dest)):
            print(f"Reused {relative}", flush=True)
            return dest
        tmp = Path(tempfile.mkdtemp(prefix=".working-" + token + "-", dir=dest.parent))
        try:
            builder(tmp)
            if guard:
                guard()
            files = hash_outputs(tmp, workers=hash_workers, hash_function=digest)
            if not files:
                raise ValueError("Empty stage outputs")
            atomic_json(tmp / "receipt.json", {"key": key, "files": files})
            if publication_guard:
                publication_guard()
            # Retain the previous complete directory until replacement succeeds.
            backup = None
            if dest.exists():
                backup = Path(tempfile.mkdtemp(prefix=".previous-" + token + "-", dir=dest.parent))
                backup.rmdir()
                atomic_json(journal, {"destination": dest.name, "backup": backup.name, "temporary": tmp.name, "key": key})
                dest.rename(backup)
            try:
                tmp.rename(dest)
            except BaseException:
                if backup is not None:
                    backup.rename(dest)
                raise
            if backup is not None:
                shutil.rmtree(backup)
                journal.unlink()
            if not shared_cache:
                gene_model_output_cleanup.record(root, relative, files)
        except BaseException:
            failed = dest.parent / (dest.name + ".failed")
            if tmp.exists():
                if failed.exists():
                    shutil.rmtree(failed)
                tmp.rename(failed)
            raise
    print(f"Completed {relative}", flush=True)
    return dest


def prepared(root, plan, name, source_snapshot=None, *, cpus=1):
    source = plan["request"]["sources"][name]
    if source_snapshot is not None:
        source_snapshot.assert_context(root, plan)
    key = {"plan": source_snapshot.plan_digest() if source_snapshot else plan_digest(root, plan), "species": name}
    def guard():
        if source_snapshot is not None:
            source_snapshot.verify_source(name)
            require_same_key(key["plan"], source_snapshot.plan_digest())
        else:
            require_same_key(key["plan"], plan_digest(root, plan))
            verify_sources(plan, [name], ["fasta", "gff", "genome"])
    guard()
    def build(tmp):
        pool = plan["request"].get("fixed_donor_pool")
        if pool and name in pool["species"]:
            prior = Path(pool["root"]) / "prepared" / name
            copy_verified_comparison(prior, tmp, {"plan": pool["plan_sha256"], "species": name},
                                     receipt_sha256=pool.get("prepared_receipts", {}).get(name), hash_workers=cpus)
            return
        options = {"rrna": plan["request"]["rrna"], "cpus": cpus} if "rrna" in plan["request"] else {}
        genes, meta = prepare_rescue_genome(source, tmp, "genes", 1.0, **options)
        atomic_json(tmp / "mapping.json", meta)
        atomic_json(tmp / "positions.json", [vars(g) for g in genes])
    publication = {'publication_guard': lambda: source_snapshot.check([name])} if source_snapshot else {}
    result = stage(root, Path("prepared") / name, key, build, guard, hash_workers=cpus, **publication)
    if "rrna" in plan["request"]:
        rescue_rrna.check_panel(result, plan["request"]["rrna"])
    return result


def parse_anchors(path):
    blocks, current = [], []
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            if current:
                blocks.append(current)
            current = []
        elif line.strip():
            fields = line.split()
            if len(fields) < 2:
                raise ValueError("Invalid anchor row")
            current.append(fields[:2])
    if current:
        blocks.append(current)
    return blocks


def align_self(cpus, cscore):
    """Retain high-identity paralogs; remove true same-ID self hits only."""
    from jcvi.apps.align import last
    from jcvi.compara.blastfilter import main as filter_synteny_hits

    last(["self.pep", "self.pep", f"--cpus={cpus}"], "prot")
    with Path("self.self.last").open() as handle, Path("self.self.last.noself").open("w") as out:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.split()
            if len(fields) < 12:
                raise ValueError("Malformed LAST protein alignment")
            if fields[0] != fields[1]:
                out.write(line)
    filter_synteny_hits(["self.self.last.noself", f"--cscore={cscore}", "--tandem_Nmax=0", "--no_strip_names"])


def build_comparison(tmp, job, dirs, params, cpus):
    """Only the BED/protein files, comparison options and toolchain affect this stage."""
    for name, side in ((job["a"], "target"), (job["b"], "query")) if job["kind"] == "pair" else ((job["a"], "self"),):
        for ext in ("bed", "pep"):
            shutil.copyfile(dirs[name] / ("genes." + ext), tmp / (side + "." + ext))
    if job["kind"] == "pair":
        run([sys.executable, "-m", "jcvi.compara.catalog", "ortholog", "target", "query",
             "--dbtype=prot", "--align_soft=diamond_blastp", "--no_strip_names", "--no_dotplot",
             "--tandem_Nmax=0", "--ignore_zero_anchor",
             f"--cpus={cpus}", f"--cscore={params['cscore']}", f"--min_size={params['min_anchors']}",
             f"--dist={params['distance']}"], tmp, "pair")
        anchors = tmp / "target.query.lifted.anchors"
        if not anchors.exists():
            raw = tmp / "target.query.anchors"
            if not raw.is_file() or raw.read_text().strip():
                raise ValueError("Pair scan did not produce a complete anchor result")
            anchors.write_text("")
    else:
        run([sys.executable, Path(__file__).resolve(), "self-align", "--cpus", cpus,
             "--cscore", params["cscore"]], tmp, "self_align")
        filtered = tmp / "self.self.last.noself.filtered"
        run([sys.executable, "-m", "kffractbias.selfscan", "scan", filtered, filtered.with_suffix(""),
             tmp / "self.bed", tmp / "unquota.anchors", f"--diagonal-bound={params['diagonal_bound']}",
             "--screening=none", "--allow-empty"], tmp, "self_scan")
        anchors = tmp / "self.self.lifted.anchors"
    atomic_json(tmp / "blocks.json", parse_anchors(anchors))


def comparison_cache_key(root, plan, job, prepared_snapshot=None):
    if prepared_snapshot is not None:
        prepared_snapshot.assert_context(root, plan)
        prepared_snapshot.check_job(job)
    names = sorted({job["a"], job["b"]})
    tools = plan["request"]["tools"]
    owners = ("locuskit", "jcvi", "biopython", "numpy", "natsort", "more-itertools", "python",
              "diamond", "diamond_sha256", "lastal", "lastal_sha256", "lastdb", "lastdb_sha256")
    modules = {k: v for k, v in tools["source_hashes"].items() if k.startswith(("locuskit.", "kffractbias.", "jcvi."))}
    algorithm = "\n".join(inspect.getsource(f) for f in (build_comparison, align_self, parse_anchors, run))
    return {"schema": 1, "job": {k: job[k] for k in ("a", "b", "kind")},
            "inputs": {n: {ext: (prepared_snapshot.file_digest(n, "genes." + ext) if prepared_snapshot
                                else digest(root / "prepared" / n / ("genes." + ext))) for ext in ("bed", "pep")} for n in names},
            "parameters": {k: plan["request"]["parameters"][k] for k in ("cscore", "min_anchors", "distance", "diagonal_bound")},
            "tools": {k: tools[k] for k in owners}, "source_hashes": modules,
            "algorithm_sha256": hashlib.sha256(algorithm.encode()).hexdigest()}


def copy_verified_comparison(source, destination, key, hash_workers=1, *, receipt_sha256=None,
                             share_checkpoint=False, share_members=()):
    """Hash source bytes while copying into a fresh stage, then rehash outputs.

    One invocation's source/receipt/path observations fence the complete copy;
    no checksum or successful proof survives this call.
    """
    try:
        from refinement_receipt_snapshot import _ReceiptProof
    except ImportError:
        from .refinement_receipt_snapshot import _ReceiptProof
    source, destination = Path(source).absolute(), Path(destination).absolute()
    first, second = source.resolve(), destination.resolve()
    if first == second or first in second.parents or second in first.parents:
        raise ValueError("Comparison copy destination overlaps its source")
    proof = _ReceiptProof(source)
    receipt_path = source / "receipt.json"
    receipt_sha256 = receipt_sha256 or digest(receipt_path)
    receipt = proof.receipt(receipt_path, receipt_sha256)
    if receipt["key"] != key:
        raise ValueError("Comparison cache incomplete or corrupted")
    linked = set()
    if share_checkpoint or share_members:
        try:
            from rescue_checkpoint_storage import SHARED, link_member
        except ImportError:
            from .rescue_checkpoint_storage import SHARED, link_member
        shareable = SHARED if share_checkpoint else frozenset(share_members)
        for relative in shareable & receipt["files"].keys():
            target = destination / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            if link_member(source / relative, target):
                linked.add(relative)
        # Linking updates ctime. Start a fresh proof before validating bytes.
        proof = _ReceiptProof(source)
        proof.receipt(receipt_path, receipt_sha256)

    def copy_member(path):
        relative = str(path.relative_to(source))
        expected = receipt["files"][relative]
        target = destination / relative
        if relative in linked:
            if not os.path.samefile(path, target) or digest(target) != expected:
                raise ValueError("Predictor checkpoint changed during sharing")
            return expected
        target.parent.mkdir(parents=True, exist_ok=True)
        copied = hashlib.sha256()
        with os.fdopen(os.open(source / relative, os.O_RDONLY | os.O_NONBLOCK), "rb") as src:
            if not stat.S_ISREG(os.fstat(src.fileno()).st_mode):
                raise ValueError("Comparison cache member must be a regular file")
            # Stage builders supply new directories. Exclusive creation also
            # prevents truncating an existing symlink or shared writable inode.
            with target.open("xb") as dst:
                for chunk in iter(lambda: src.read(1024 * 1024), b""):
                    dst.write(chunk)
                    copied.update(chunk)
        if copied.hexdigest() != expected or digest(target) != expected:
            raise ValueError("Comparison cache changed during copying")
        return expected
    # A network filesystem can wait for each output close to finish remotely.
    # Overlap independent member copies within the existing worker CPU budget.
    hash_paths(source, (source / relative for relative in receipt["files"]),
               workers=hash_workers, hash_function=copy_member)
    proof.check()


def synteny(root, plan, index, cpus, comparison_cache=None, prepared_snapshot=None):
    jobs = plan["synteny_jobs"]
    if not 1 <= index <= len(jobs):
        raise ValueError("Synteny index outside frozen plan")
    job = jobs[index - 1]
    if prepared_snapshot is not None:
        prepared_snapshot.assert_context(root, plan)
        prepared_snapshot.check_job(job)
    dirs = {n: prepared_snapshot.prepared(n) if prepared_snapshot else prepared(root, plan, n, cpus=cpus)
            for n in {job["a"], job["b"]}}
    params = plan["request"]["parameters"]
    key = comparison_key(root, job, prepared_snapshot)
    cache_key = comparison_cache_key(root, plan, job, prepared_snapshot)
    cache_root = (comparison_cache or root.parent / "gene_model_rescue_comparison_cache").resolve()
    if cache_root == root or root in cache_root.parents:
        raise ValueError("Comparison cache must be outside the frozen rescue output")
    cache_id = hashlib.sha256(json.dumps(cache_key, sort_keys=True).encode()).hexdigest()
    def guard():
        if prepared_snapshot is not None:
            prepared_snapshot.plan_digest()
        else:
            plan_digest(root, plan)
        require_same_key(key, comparison_key(root, job, prepared_snapshot))
        require_same_key(cache_key, comparison_cache_key(root, plan, job, prepared_snapshot))
    def build(tmp):
        publication = {'publication_guard': lambda: prepared_snapshot.check_job(job)} if prepared_snapshot else {}
        if not comparison_cache and gene_model_output_cleanup.roots().get("rescue") == root and (
                root / gene_model_output_cleanup.WORK / "owner.json").is_file():
            # The registered job itself is the restart checkpoint until finalization.
            build_comparison(tmp, job, dirs, params, cpus)
            atomic_json(tmp / "job.json", job)
            return
        cached = stage(cache_root, Path("comparisons") / cache_id, cache_key,
                       lambda output: build_comparison(output, job, dirs, params, cpus), guard,
                       shared_cache=True, **publication)
        copy_verified_comparison(cached, tmp, cache_key, hash_workers=cpus)
        atomic_json(tmp / "job.json", job)
        atomic_json(tmp / "cache.json", {"cache_key": cache_key, "cache_receipt_sha256": digest(cached / "receipt.json")})
    publication = {'publication_guard': lambda: prepared_snapshot.check_job(job)} if prepared_snapshot else {}
    return stage(root, Path("synteny") / job["id"], key, build, guard, **publication)


def comparison_key(root, job, prepared_snapshot=None, *, dependency_snapshot=None, plan_hash=None):
    if prepared_snapshot is not None and (dependency_snapshot is not None or plan_hash is not None):
        raise ValueError('Choose one preparation verification context')
    if prepared_snapshot is not None:
        prepared_snapshot.assert_context(root)
        prepared_snapshot.check_job(job)
        return {"plan": prepared_snapshot.plan_digest(), "job": job,
                "prepared": {n: prepared_snapshot.receipt_digest(n) for n in sorted({job["a"], job["b"]})}}
    if plan_hash is None:
        plan_hash = digest(root / "plan.json")
    names = sorted({job["a"], job["b"]})
    check = verified if dependency_snapshot is None else lambda directory, key: verified_dependency(dependency_snapshot, directory, key)
    for name in names:
        if not check(root / "prepared" / name, {"plan": plan_hash, "species": name}):
            raise ValueError("Prepared annotation incomplete or corrupted: " + name)
    return {"plan": plan_hash, "job": job,
            "prepared": {n: digest(root / "prepared" / n / "receipt.json") for n in names}}


def local_flanks(left, right):
    """Match parallel donor paths in rank order, retaining all equal-cost ties."""
    if len(left) == len(right):
        return list(zip(left, right, strict=True))
    swapped = len(left) > len(right)
    small, large = (right, left) if swapped else (left, right)
    costs = [[0] * (len(large) + 1)] + [[math.inf] * (len(large) + 1) for _ in small]
    for i in range(1, len(small) + 1):
        for j in range(1, len(large) + 1):
            costs[i][j] = min(costs[i][j - 1], costs[i - 1][j - 1] + abs(small[i - 1][0] - large[j - 1][0]))
    pending, visited, matches = [(len(small), len(large))], set(), set()
    while pending:
        i, j = pending.pop()
        if not i or not j or (i, j) in visited:
            continue
        visited.add((i, j))
        if costs[i][j] == costs[i][j - 1]:
            pending.append((i, j - 1))
        if costs[i][j] == costs[i - 1][j - 1] + abs(small[i - 1][0] - large[j - 1][0]):
            pair = (small[i - 1], large[j - 1])
            matches.add(tuple(reversed(pair)) if swapped else pair)
            pending.append((i - 1, j - 1))
    return sorted(matches)


def candidate_intervals(target, donor, blocks, target_positions, donor_positions, params):
    """Two flanking anchors per block, independent of hits in other WGD copies."""
    by_chr = defaultdict(list)
    for gene in donor_positions.values():
        by_chr[gene["seqid"]].append(gene)
    rank = {}
    for genes in by_chr.values():
        genes.sort(key=lambda g: (g["start"], g["end"], g["gene_id"]))
        rank.update({g["gene_id"]: i for i, g in enumerate(genes)})
    candidates = []
    for block_index, block in enumerate(blocks, 1):
        if any(a not in target_positions or b not in donor_positions for a, b in block):
            raise ValueError("Anchor ID missing from prepared annotation")
        chromosomes = defaultdict(lambda: defaultdict(set))
        for a, b in block:
            chromosomes[(target_positions[a]["seqid"], donor_positions[b]["seqid"])][a].add(b)
        flanks = []
        for _, groups in sorted(chromosomes.items()):
            ordered = sorted(groups, key=lambda a: (target_positions[a]["start"], target_positions[a]["end"], a))
            for a, c in zip(ordered, ordered[1:], strict=False):
                left = sorted((rank[b], b) for b in groups[a])
                right = sorted((rank[d], d) for d in groups[c])
                # Lifted blocks can merge parallel WGD copies. Follow adjacent
                # target anchors and parallel donor paths, rather than
                # interleaving copies by donor rank alone.
                flanks.extend(((a, b), (c, d)) for (_, b), (_, d) in local_flanks(left, right))
        for (a, b), (c, d) in flanks:
            left, right = target_positions[a], target_positions[c]
            first, last = donor_positions[b], donor_positions[d]
            if first["seqid"] != last["seqid"] or left["seqid"] != right["seqid"] or a == c:
                continue
            lo, hi = sorted((left, right), key=lambda g: g["start"])
            start, end = lo["end"], hi["start"]
            if not 0 < end - start <= params["max_interval"]:
                continue
            lower, upper = sorted((rank[b], rank[d]))
            for gene in by_chr[first["seqid"]][lower + 1:upper]:
                if target == donor and gene["seqid"] == lo["seqid"] and gene["start"] < end and gene["end"] > start:
                    continue
                value = {"target": target, "donor": donor, "query": gene["gene_id"], "seqid": lo["seqid"],
                         "start": max(0, start - params["padding"]), "end": end + params["padding"],
                         "expected_start": start, "expected_end": end,
                         "block": block_index, "left_anchor": lo["gene_id"], "right_anchor": hi["gene_id"],
                         "donor_left_anchor": b, "donor_right_anchor": d,
                         "orientation": "+" if rank[b] < rank[d] else "-"}
                value["expected_strand"] = gene["strand"] if value["orientation"] == "+" else {"+": "-", "-": "+"}.get(gene["strand"], ".")
                value["id"] = "region_" + hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()[:20]
                candidates.append(value)
    return candidates


def candidates(root, plan, name):
    params = parameters_for(plan["request"], name)
    position = {}
    def positions(n):
        if n not in position:
            position[n] = {g["gene_id"]: g for g in json.loads((root / "prepared" / n / "positions.json").read_text())}
        return position[n]
    result = []
    for job in plan["synteny_jobs"]:
        a, b = job["a"], job["b"]
        if name not in {a, b} or (a != b and (b if name == a else a) not in plan["donors"][name]):
            continue
        directory = root / "synteny" / job["id"]
        if not verified(directory, comparison_key(root, job)):
            raise ValueError("Comparison incomplete or corrupted: " + job["id"])
        blocks = json.loads((directory / "blocks.json").read_text())
        for target, donor, reverse in ((a, b, False), (b, a, True)):
            if target != name:
                continue
            oriented = [[[y, x] for x, y in block] for block in blocks] if reverse else blocks
            found = candidate_intervals(target, donor, oriented, positions(target), positions(donor), params)
            for row in found:
                row["comparison"] = job["id"]
            result.extend(found)
    return list({r["id"]: r for r in result}.values())


def rescue_key(root, plan, name, *, dependency_snapshot=None, plan_hash=None):
    jobs = [j for j in plan["synteny_jobs"] if name in {j["a"], j["b"]}
            and (j["a"] == j["b"] or (j["b"] if name == j["a"] else j["a"]) in plan["donors"][name])]
    # A cohort finalizer can supply its command-local, fenced plan digest.
    comparison_plan_hash = plan_hash
    if plan_hash is None:
        plan_hash = plan_digest(root, plan)
    check = verified if dependency_snapshot is None else lambda directory, key: verified_dependency(dependency_snapshot, directory, key)
    for job in jobs:
        comparison = comparison_key(root, job, dependency_snapshot=dependency_snapshot,
                                    plan_hash=comparison_plan_hash)
        if not check(root / "synteny" / job["id"], comparison):
            raise ValueError("Comparison incomplete or corrupted: " + job["id"])
    donors = [name, *plan["donors"][name]]
    for donor in donors:
        if not check(root / "prepared" / donor, {"plan": plan_hash, "species": donor}):
            raise ValueError("Prepared annotation incomplete or corrupted: " + donor)
    cache = plan["request"].get("prediction_cache")
    if cache:
        expected = {**cache, "species": {name: cache["species"][name]} if name in cache["species"] else {}}
        require_same_key(expected, frozen_prediction_cache_key(cache["root"], [name]))
    return {"plan": plan_hash, "species": name,
            "comparisons": {j["id"]: digest(root / "synteny" / j["id"] / "receipt.json") for j in jobs},
            "prepared": {n: digest(root / "prepared" / n / "receipt.json") for n in donors}}


def attributes(text):
    return {k: unquote(v) for field in text.split(";") if "=" in field for k, v in [field.split("=", 1)]}


def read_miniprot(path):
    return list(iter_miniprot(miniprot_lines(path)))


def iter_miniprot(lines):
    """Yield completed predictions without retaining another expanded array."""
    current = None
    paf = None
    for line in lines:
        line = line.rstrip("\r\n")
        if line.startswith("##PAF\t"):
            if current is not None:
                yield current
                current = None
            f = line.split("\t")[1:]
            if len(f) < 12:
                raise ValueError("Invalid embedded miniprot PAF")
            if f[5] == "*":  # -u emits PAF records for unmapped proteins too.
                paf = None
                continue
            tags = {v[:2]: v[5:] for v in f[12:]}
            cigar = tags.get("cg", "")
            if not re.fullmatch(r"(?:[1-9]\d*[MIDFGNUV])+", cigar):
                raise ValueError("Mapped miniprot record lacks valid protein CIGAR")
            operations = [(int(n), op) for n, op in re.findall(r"(\d+)([MIDFGNUV])", cigar)]
            span = int(f[3]) - int(f[2])
            consumed = sum(n if op in "MI" else 1 if op in "GUV" else 0 for n, op in operations)
            aligned = sum(n if op == "M" else 1 if op in "GUV" else 0 for n, op in operations)
            if not 0 <= int(f[2]) < int(f[3]) <= int(f[1]) or consumed != span:
                raise ValueError("Inconsistent miniprot query coordinates and CIGAR")
            paf = {"coverage": aligned / int(f[1]), "query_span_coverage": span / int(f[1]), "query_start": int(f[2]),
                   "query_end": int(f[3]), "query_length": int(f[1]),
                   "frameshift": any(op in "FG" for _, op in operations) or int(tags.get("fs", 0)) > 0,
                   "paf_query": f[0], "paf_seqid": f[5], "paf_strand": f[4], "paf": line}
        elif not line.startswith("#") and line.strip():
            f = line.split("\t")
            if len(f) != 9:
                raise ValueError("Invalid miniprot GFF row")
            attr = attributes(f[8])
            if f[2] == "mRNA":
                if paf is None:
                    raise ValueError("miniprot GFF requires embedded PAF records")
                current = {**paf, "query": attr["Target"].split()[0], "seqid": f[0], "strand": f[6],
                           "identity": float(attr.get("Identity", 0)), "cds": [], "id": attr["ID"]}
                if (current["query"], f[0], f[6]) != (paf["paf_query"], paf["paf_seqid"], paf["paf_strand"]):
                    raise ValueError("miniprot GFF and PAF do not describe the same model")
                paf = None
            elif f[2] == "CDS":
                if current is None or attr.get("Parent") != current["id"]:
                    raise ValueError("Unbound miniprot CDS")
                if (f[0], f[6]) != (current["seqid"], current["strand"]):
                    raise ValueError("miniprot CDS has inconsistent contig/strand")
                current["cds"].append([int(f[3]) - 1, int(f[4]), int(f[7])])
    if current is not None:
        yield current


def miniprot_lines(path):
    """Stream large predictor output without a second full text/list copy."""
    with Path(path).open() as handle:
        for line in handle:
            yield line.rstrip("\r\n")


def validate_model(model, genome, code, params):
    """Check assembled CDS in transcription order without repairing disruptions."""
    problems = []
    if model["strand"] not in {"+", "-"}:
        raise ValueError("Predicted CDS has unknown strand")
    exons = sorted([list(e) for e in model["cds"]], reverse=model["strand"] == "-")
    if not exons:
        return {**model, "problems": ["no_cds"], "sequence": ""}
    if model["frameshift"]:
        problems.append("frameshift")
    if any(not math.isfinite(model[key]) or not 0 <= model[key] <= 1 for key in ("coverage", "identity")):
        raise ValueError("Invalid alignment coverage or identity")
    problems.extend(homology_problems(model["coverage"], model["identity"], params))
    seq = ""
    cumulative = 0
    minimum_intron = params.get("min_intron", DEFAULT_MIN_INTRON)
    for i, (start, end, phase) in enumerate(exons):
        if start < 0 or end > genome.get_reference_length(model["seqid"]) or end <= start:
            raise ValueError("Predicted CDS outside genome")
        if phase != (3 - cumulative % 3) % 3:
            problems.append("invalid_phase")
        piece = genome.fetch(model["seqid"], start, end).upper()
        seq += str(Seq(piece).reverse_complement()) if model["strand"] == "-" else piece
        cumulative += end - start
        if i:
            prev = exons[i - 1]
            intron_start, intron_end = (prev[1], start) if model["strand"] == "+" else (end, prev[0])
            if intron_end - intron_start < 4:
                problems.append("invalid_splice")
            else:
                if intron_end - intron_start < minimum_intron:
                    problems.append("short_coding_intron")
                if intron_end - intron_start > params.get("max_intron", math.inf):
                    problems.append("intron_too_long")
                donor = genome.fetch(model["seqid"], intron_start, intron_start + 2).upper()
                acceptor = genome.fetch(model["seqid"], intron_end - 2, intron_end).upper()
                splice = (donor, acceptor) if model["strand"] == "+" else (
                    str(Seq(acceptor).reverse_complement()), str(Seq(donor).reverse_complement()))
                if splice not in {("GT", "AG"), ("GC", "AG"), ("AT", "AC")}:
                    problems.append("noncanonical_splice")
    ambiguous_sequence = set(seq) - set("ACGT")
    if ambiguous_sequence:
        problems.append("assembly_gap_or_ambiguity")
    gap_bases = span_gap_count(genome, model["seqid"], min(e[0] for e in exons), max(e[1] for e in exons))
    if gap_bases:
        problems.append("assembly_gap_within_model_span")
    if len(seq) % 3:
        problems.append("incomplete_frame")
    else:
        codons = CodonTable.unambiguous_dna_by_id[code]
        if seq[:3] not in codons.start_codons:
            problems.append("missing_start")
        # If the predictor omits the terminal stop, extend only if the genome
        # supplies that exact next codon; never manufacture or mask residues.
        if seq[-3:] not in codons.stop_codons:
            last = exons[-1]
            start, end = (last[1], last[1] + 3) if model["strand"] == "+" else (last[0] - 3, last[0])
            stop = genome.fetch(model["seqid"], max(0, start), min(end, genome.get_reference_length(model["seqid"]))).upper()
            if model["strand"] == "-":
                stop = str(Seq(stop).reverse_complement())
            if len(stop) == 3 and stop in codons.stop_codons and start >= 0:
                seq += stop
                if model["strand"] == "+":
                    last[1] += 3
                else:
                    last[0] -= 3
            else:
                problems.append("missing_stop")
        missing_stop = "missing_stop" in problems
        if code == 1 and not ambiguous_sequence:
            # Standard stop codons do not overlap one another. Only matches at
            # codon boundaries before the terminal codon are internal stops.
            limit = len(seq) if missing_stop else len(seq) - 3
            internal_stop = any(match.start() % 3 == 0 for match in _STANDARD_STOP.finditer(seq, 0, limit))
        else:
            translation = str(Seq(seq).translate(table=code))
            internal_stop = "*" in translation[:-1] or (missing_stop and "*" in translation)
        if internal_stop:
            problems.append("internal_stop")
    return {**model, "cds": exons, "sequence": seq, "genetic_code": code, "assembly_ambiguous_bases": gap_bases,
            "problems": sorted(set(problems))}


def overlaps(a, b):
    return a["seqid"] == b["seqid"] and a["start"] < b["end"] and b["start"] < a["end"]


def check_interval(model):
    evidence = model.get('evidence', {})
    boundary = model.get('boundary_revalidation', {})
    nonstructural = {'unanchored_genome_search', 'outside_expected_synteny_interval',
                    'overlap_existing_annotation', 'competing_new_models', 'ambiguous_coding_path_representative',
                    'ambiguous_annevo_coding_path_representative'}
    direct = bool(model.get('sequence')) and not (set(model.get('problems', ())) - nonstructural)
    donor = evidence.get('donor')
    model['presence_evidence'] = {
        'supports_intact_homolog': bool(donor and (direct or boundary.get('supports_intact_homolog'))),
        'basis': 'verified_boundary_paths' if boundary.get('supports_intact_homolog') else 'validated_genomic_cds_and_donor_alignment',
        'external_donor_species': [donor] if donor and donor != evidence.get('target') else [],
        'orthology': 'unassigned', 'expected_copy': 'unassigned'}
    region = model["evidence"]
    if region.get("genome_only"):
        model["problems"].append("unanchored_genome_search")
        return model
    if (model["seqid"] != region["seqid"] or not model["cds"]
            or min(s for s, _, _ in model["cds"]) < region["expected_start"]
            or max(e for _, e, _ in model["cds"]) > region["expected_end"]):
        model["problems"].append("outside_expected_synteny_interval")
    return model


def archive_interval(archive, directory):
    """Archive private scratch and release its entries in one traversal."""
    def drain(path, member):
        with os.scandir(path) as entries:
            children = sorted(entries, key=lambda entry: entry.name)
        for entry in children:
            child = member / entry.name
            if entry.is_dir(follow_symlinks=False):
                drain(entry.path, child)
            elif entry.is_file(follow_symlinks=False):
                archive.write(entry.path, child)
                os.unlink(entry.path)
            else:
                raise ValueError(f"Unsupported predictor scratch entry: {entry.path}")
        os.rmdir(path)

    drain(directory, Path("intervals") / directory.name)


def search_intervals(tmp, windows, proteins, genome, code, max_intron, cpus, interval_workers=None,
                     retain_inputs=False, *, compact=False, deduplicate_queries=False, executable="miniprot"):
    """Bound pending work and retain input order, with total threads <= cpus.

    Only the submitting thread fetches from pysam's seekable FASTA handle.
    Alignments remain independent so other WGD intervals cannot compete.
    Deduplicated searches restore donor-specific records before archiving.
    """
    workers = min(cpus, len(windows)) if interval_workers is None else interval_workers
    if cpus < 1 or (windows and not 1 <= workers <= cpus):
        raise ValueError("Interval workers must be positive and no greater than cpus")
    if compact and retain_inputs:
        raise ValueError("Retained interval inputs require directory output")
    if deduplicate_queries and retain_inputs:
        raise ValueError("Deduplicated interval searches do not retain predictor FASTAs")
    interval_dir = tmp / "intervals"
    if not compact:
        interval_dir.mkdir()
    if not windows:
        return []
    threads = cpus // workers
    def predict(directory, representatives):
        run([executable, "-u", "-T", code, "-t", threads, "-G", max_intron,
             "-N", MINIPROT_MAX_SECONDARY, f"--outs={MINIPROT_OUTPUT_SCORE_RATIO}",
             "--gff", directory / "region.fa", directory / "queries.fa"],
            directory, "miniprot", directory / "models.gff")
        models = directory / "models.gff"
        if representatives and any(query != representative for query, representative in representatives.items()):
            expanded = directory / "expanded.gff"
            expand_miniprot_queries(models, expanded, representatives)
            expanded.replace(models)
        result = read_miniprot(models)
        if not retain_inputs:
            (directory / "region.fa").unlink()
            (directory / "queries.fa").unlink()
        return result
    pending, predictions = deque(), []
    with ExitStack() as stack:
        archive = None
        if compact:
            interval_dir = Path(stack.enter_context(tempfile.TemporaryDirectory(prefix="gg-rescue-intervals-")))
            archive = stack.enter_context(zipfile.ZipFile(
                tmp / INTERVAL_ARCHIVE, "x", compression=zipfile.ZIP_DEFLATED, compresslevel=1))
        metadata = stack.enter_context(gzip.open(tmp / LOCAL_RECORDS, "wt", compresslevel=1))
        executor = stack.enter_context(ThreadPoolExecutor(max_workers=workers))

        def collect():
            directory, future = pending.popleft()
            try:
                result = future.result()
            except Exception as exc:
                if archive is not None:
                    try:
                        archive_interval(archive, directory)
                    except Exception as archive_error:
                        exc.add_note(f"Could not archive interval {directory.name}: {archive_error}")
                    else:
                        exc.add_note(f"Failed interval {directory.name} diagnostics retained in {INTERVAL_ARCHIVE}")
                raise
            predictions.extend(result)
            if archive is not None:
                archive_interval(archive, directory)

        for i, ((seqid, start, end), queries) in enumerate(windows.items(), 1):
            directory = interval_dir / str(i)
            directory.mkdir()
            sequence = genome.fetch(seqid, start, end)
            (directory / "region.fa").write_text(f">interval\n{sequence}\n")
            write_record(metadata, local_record(i, (seqid, start, end), queries, proteins, sequence))
            query_fasta = directory / "queries.fa"
            representatives = None
            if deduplicate_queries:
                representatives = write_unique_queries(queries, proteins, query_fasta)
            else:
                with query_fasta.open("w") as out:
                    for region in queries:
                        out.write(f">{region['id']}\n{proteins[region['donor']][region['query']]}\n")
            pending.append((directory, executor.submit(predict, directory, representatives)))
            if len(pending) >= workers * 2:
                collect()
        while pending:
            collect()
    return predictions


def write_local_search_inputs(directory, windows, proteins, genome):
    """Materialize diagnostics only for local queries requiring a new search.

    Candidate evidence and genome-search coverage live in their verified JSON/
    TSV receipts. These FASTAs are optional local-search diagnostics, so a fully
    covered cache needs neither file nor a repeated fetch of every old interval.
    """
    if not windows:
        return
    with (directory / "regions.fa").open("w") as out, (directory / "queries.fa").open("w") as queries:
        for (seqid, start, end), regions in windows.items():
            sequence = genome.fetch(seqid, start, end)
            for region in regions:
                queries.write(f">{region['id']}\n{proteins[region['donor']][region['query']]}\n")
                out.write(f">{region['id']}\n{sequence}\n")


def write_unique_queries(regions, proteins, path=None):
    """Exact sequence equality only; map every original candidate to its first representative."""
    representatives, by_sequence = {}, {}
    with ExitStack() as stack:
        out = stack.enter_context(path.open("w")) if path is not None else None
        for region in regions:
            sequence = proteins[region["donor"]][region["query"]]
            if region["id"] in representatives:
                raise ValueError("Duplicate candidate ID in genome search")
            representative = by_sequence.get(sequence)
            if representative is None:
                representative = region["id"]
                by_sequence[sequence] = representative
                if out is not None:
                    out.write(f">{representative}\n{sequence}\n")
            representatives[region["id"]] = representative
    return representatives


def expand_miniprot_queries(source, destination, representatives):
    """Restore query order, names, PAF and GFF IDs before the existing model reader/QC."""
    lines = iter(expand_miniprot_lines(source, representatives))
    first = next(lines, None)
    with destination.open("w") as out:
        if first is not None:
            out.write(first)
        out.writelines(lines)


def _index_miniprot_blocks(handle, known):
    """Record exact byte ranges, coalescing adjacent PAF records of the same query."""
    spans, headers = defaultdict(list), []
    position, start, query = 0, 0, None
    for line in handle:
        offset = position
        position += len(line) if line.isascii() else len(line.encode("utf-8"))
        if line.startswith("##PAF\t"):
            fields = line.rstrip("\r\n").split("\t", 12)
            if len(fields) < 13 or fields[1] not in known:
                raise ValueError("Genome search returned an invalid/unknown representative")
            if query != fields[1] or offset - start >= 1024 * 1024:
                if query is not None:
                    spans[query].append((start, offset))
                start, query = offset, fields[1]
        elif query is None:
            if not line.startswith("#") and line.strip():
                raise ValueError("Genome search GFF lacks embedded PAF")
            headers.append(line.replace("\r\n", "\n").replace("\r", "\n"))
    if query is not None:
        spans[query].append((start, position))
    if spans.keys() != known:
        raise ValueError("Genome search did not report every representative with -u")
    return headers, spans


def expand_miniprot_lines(source, representatives):
    """Restore legacy GFF bytes from the original file with a bounded block cache."""
    with source.open(encoding="utf-8", newline="") as handle:
        fd = handle.fileno()
        before = os.fstat(fd)
        headers, spans = _index_miniprot_blocks(handle, set(representatives.values()))
        number = 0
        yield from headers
        cache, cache_bytes = OrderedDict(), 0
        max_cache_bytes = 16 * 1024 * 1024
        for original, representative in representatives.items():
            for span in spans[representative]:
                if span in cache:
                    block, _ = cache[span]
                    cache.move_to_end(span)
                else:
                    start, end = span
                    # Read only this span from the indexed file descriptor.
                    raw = os.pread(fd, end - start, start)
                    if len(raw) != end - start:
                        raise OSError("Representative miniprot GFF changed during expansion")
                    block = raw.decode("utf-8").replace("\r\n", "\n").replace("\r", "\n")
                    weight = sys.getsizeof(block) + 128
                    if weight <= max_cache_bytes:
                        while cache_bytes + weight > max_cache_bytes:
                            _, (_, removed) = cache.popitem(last=False)
                            cache_bytes -= removed
                        cache[span] = block, weight
                        cache_bytes += weight
                identifiers = {}
                for line in block.splitlines(keepends=True):
                    if line.startswith("##PAF\t"):
                        identifiers = {}
                        _, _, suffix = line.rstrip("\n").split("\t", 2)
                        yield "##PAF\t" + original + "\t" + suffix + "\n"
                    elif not line.startswith("#") and line.strip():
                        fields = line.rstrip("\n").split("\t", 8)
                        if len(fields) != 9 or "\t" in fields[8]:
                            raise ValueError("Invalid representative miniprot GFF row")
                        values = fields[8].split(";")
                        if fields[2] == "mRNA":
                            old = attributes(fields[8])["ID"]
                            match = re.fullmatch(r"MP(\d+)", old)
                            if not match:
                                raise ValueError("Unexpected miniprot model ID")
                            number += 1
                            identifiers[old] = "MP" + str(number).zfill(len(match[1]))
                        rewritten = []
                        for value in values:
                            if value.startswith(("ID=", "Parent=")):
                                key, token = value.split("=", 1)
                                if token not in identifiers:
                                    raise ValueError("Unbound representative miniprot feature")
                                value = key + "=" + identifiers[token]
                            elif value.startswith("Target="):
                                target = value[len("Target="):].split(" ", 1)
                                if target[0] != representative or len(target) != 2:
                                    raise ValueError("Inconsistent representative miniprot Target")
                                value = "Target=" + original + " " + target[1]
                            rewritten.append(value)
                        fields[8] = ";".join(rewritten)
                        yield "\t".join(fields) + "\n"
                    else:
                        yield line

        after = os.fstat(fd)
        if (before.st_size, before.st_mtime_ns, before.st_ctime_ns) != (
                after.st_size, after.st_mtime_ns, after.st_ctime_ns):
            raise OSError("Representative miniprot GFF changed during expansion")


def output_storage(plan):
    value = plan["request"].get("output_storage", {"format": "legacy", "retain_search_inputs": True})
    if (not isinstance(value, dict) or set(value) - {"format", "retain_search_inputs", "diagnostics"}
            or not {"format", "retain_search_inputs"} <= value.keys()
            or not isinstance(value.get("diagnostics", "legacy"), str)
            or value.get("diagnostics", "legacy") not in {"summary", "full", "legacy"}
            or not isinstance(value["format"], str) or value["format"] not in {"compact", "legacy"}
            or type(value["retain_search_inputs"]) is not bool):
        raise ValueError("Unknown or malformed rescue output-storage configuration")
    return value


PREDICTION_STATE = "prediction_state.json"
LOCAL_VALIDATED = "local_validated.jsonl.gz"
TARGETED_VALIDATED = "targeted_validated.json"


@dataclass(frozen=True, slots=True)
class _PackedCandidateAudit:
    payload: bytes
    may_have_boundary_alternatives: bool


class CandidateAuditStore:
    """Keep Miniprot audit payloads packed until decisions or publication need them."""

    _FIELDS = ("terminal_completion", "boundary_revalidation")

    def compact(self, model):
        for field in self._FIELDS:
            value = model.get(field)
            if type(value) is dict:
                # These snapshots are produced and read in the same process.
                # Checkpoints and published records keep their existing format.
                model[field] = _PackedCandidateAudit(
                    marshal.dumps(value),
                    field == "boundary_revalidation" and value.get("status") == "ambiguous",
                )
        return model

    def read_local_checkpoint(self, lines, *, compact=True):
        # Each JSON line normally allocates a new copy of its field names.
        # Share those keys across the retained records and nested evidence.
        decoder = json.JSONDecoder(object_pairs_hook=lambda pairs: {sys.intern(key): value for key, value in pairs})
        for line in lines:
            model = decoder.decode(line)
            yield self.compact(model) if compact else model

    def boundary_source(self, model):
        """Expose a full boundary audit only for possibly ambiguous paths."""
        audit = model.get("boundary_revalidation")
        if not isinstance(audit, _PackedCandidateAudit):
            return model
        if audit.may_have_boundary_alternatives:
            return {**model, "boundary_revalidation": marshal.loads(audit.payload)}
        return None

    def _restore_fields(self, model):
        for field in self._FIELDS:
            value = model.get(field)
            if isinstance(value, _PackedCandidateAudit):
                model[field] = marshal.loads(value.payload)

    def restore_model(self, model):
        """Restore the standard audit dictionaries in the original field order."""
        self._restore_fields(model)
        if (alternatives := model.get("alternative_coding_paths")):
            # A refinement candidate may still share these packed paths.
            restored = [alternative.copy() for alternative in alternatives]
            for alternative in restored:
                self._restore_fields(alternative)
            model["alternative_coding_paths"] = restored
        return model


class DeferredPredictions:
    """Spool intrinsically rejected mappings, retaining their exact stream order.

    Use one anonymous scratch file, never part of a checkpoint or publication.
    Only this process writes and reads the marshal payloads. An ordinal counts
    retained rows, so we need no in-memory offset or placeholder per rejection.
    """

    def __init__(self, directory, *, native):
        self.directory = directory
        self.native = native
        self.stream = None
        self.pending = []
        self.bases = 0
        self.detected = set()
        self.count = 0

    def close(self):
        if self.stream is not None:
            self.stream.close()

    def can_defer(self, model):
        # Placement flags can be cleared, and even a rejected alternative
        # boundary may supply a complete candidate. Native engines also use
        # partial terminal matches and *all* genome-only placement windows.
        if not set(model["problems"]) - {"outside_expected_synteny_interval",
                                         "unanchored_genome_search", "overlap_existing_annotation"}:
            return False
        if (model.get("boundary_revalidation") or {}).get("status") == "ambiguous":
            return False
        if self.native and (model["evidence"].get("genome_only") or
                            not set(model["problems"]) - {"missing_start", "missing_stop", "unanchored_genome_search"}):
            return False
        return True

    def _flush(self):
        if not self.pending:
            return
        if self.stream is None:
            self.stream = tempfile.TemporaryFile(dir=self.directory)
            try:
                import zstandard
            except ImportError:
                self.compress = lambda data: zlib.compress(data, 1)
                self.decompress = zlib.decompress
            else:
                self.compress = zstandard.ZstdCompressor(level=1, write_checksum=True).compress
                self.decompress = zstandard.ZstdDecompressor().decompress
        marshal.dump(self.compress(marshal.dumps(self.pending)), self.stream)
        self.pending = []
        self.bases = 0

    def extend(self, retained, predictions, audits):
        for model in predictions:
            if not self.can_defer(model):
                retained.append(audits.compact(model))
                continue
            self.detected.add(model["query"])
            self.pending.append((len(retained), model))
            self.bases += len(model.get("sequence") or "") + len(model.get("paf") or "")
            self.count += 1
            if len(self.pending) >= 128 or self.bases >= 1024 * 1024:
                self._flush()

    def merge(self, retained, ownership):
        """Reapply the same ownership rules, then restore exact input order."""
        self._flush()
        if self.stream is not None:
            self.stream.seek(0)
            emitted = seen = 0
            while seen < self.count:
                batch = marshal.loads(self.decompress(marshal.load(self.stream)))
                rows = [row for _, row in batch]
                consolidate(rows, (), None, ownership=ownership)
                for before, model in batch:
                    if model["status"] != "unresolved":
                        raise ValueError("Deferred prediction unexpectedly passed validation")
                    while emitted < before:
                        yield next(retained)
                        emitted += 1
                    yield model
                    seen += 1
        yield from retained


def write_rescue_models(directory, models, genetic_code, *, compact, publication_workers=1, packing_workers=None,
                        diagnostics="legacy", unresolved_count=0, candidate_audits=None):
    """Write candidate quality and revision views in original model order."""
    if packing_workers is None:
        packing_workers = publication_workers
    revisions = {}
    counts = rescue_diagnostics.new_counts()

    def with_quality(quality_writer):
        for model in models:
            quality = model_quality(model, genetic_code)
            if compact:
                model = model.copy()
            model["quality_evidence"] = quality
            owners = model.get("revision_owner_ids", ())
            if len(owners) == 1 and not set(model["problems"]) - {"overlap_existing_annotation"}:
                shape = (*coding_shape(model), owners[0])
                evidence = {**model["evidence"], "alignment": {"coverage": model["coverage"],
                            "identity": model["identity"], "problems": list(model["problems"])}}
                if shape not in revisions:
                    revisions[shape] = {**model, "support": []}
                revisions[shape]["support"].append(evidence)
            if quality_writer is None:
                rescue_diagnostics.update(counts, model)
            else:
                quality_writer.writerow(rescue_diagnostics.quality_row(model))
            # Compact publication expands private audit dictionaries at the
            # encoder, after the process boundary. Legacy output needs them here.
            yield candidate_audits.restore_model(model) if not compact and candidate_audits is not None else model

    def revision_models():
        # Release the packed revision bodies after the main model stream.
        shapes = list(revisions)
        for shape in shapes:
            model = revisions.pop(shape)
            yield candidate_audits.restore_model(model) if candidate_audits is not None else model

    detail = directory / rescue_diagnostics.detail_name("quality_flags.tsv", diagnostics)
    context = (contextlib.nullcontext() if diagnostics == "summary" else rescue_diagnostics.text_open(detail, "w"))
    with context as handle:
        writer = (csv.writer(handle, delimiter="\t") if diagnostics == "legacy" else
                  rescue_diagnostics.table_writer(handle)) if handle is not None else None
        if writer:
            writer.writerow(rescue_diagnostics.QUALITY)
        enriched = with_quality(writer)
        if compact:
            # The store consumes revisions after the main model stream.
            write_model_store(directory, enriched, revisions=revision_models(), publication_workers=publication_workers,
                              packing_workers=packing_workers,
                              _restore_audits=candidate_audits.restore_model if candidate_audits is not None else None)
        else:
            for _ in enriched:
                pass
            atomic_json(directory / "models.json", models)
            atomic_json(directory / "revision_candidates.json", list(revisions.values()))
            atomic_json(directory / "partial_models.json", [m for m in models if m.get("partial_evidence", {}).get("partial")])

    if diagnostics == "summary":
        atomic_json(directory / rescue_diagnostics.SUMMARY,
                    {"schema": 1, **counts, "unresolved_queries": unresolved_count})


def rescue(root, plan, name, cpus, interval_workers=None, *, phase="all", protein_evidence=None):
    with ReceiptSnapshot(lambda directory, key: verified(directory, key, hash_workers=cpus)) as dependencies:
        contract = (plan['request'].get('admission_cache') or {}).get('contract', {})
        if contract.get('scope') == 'protein_evidence':
            import rescue_oriongeno_admission
            if protein_evidence is None or name not in plan['species'] or phase != 'all':
                raise ValueError('Use protein_evidence.py rescue with the pinned evidence configuration')
            require_same_key(contract['policy'], protein_evidence.contract)
            return rescue_oriongeno_admission.extend_worker(root, plan, name, cpus, dependencies,
                                                            protein_evidence=protein_evidence)
        if protein_evidence is not None and not plan['request'].get('protein_decision'):
            raise ValueError('Protein evidence requires a dedicated replay plan or a pinned rescue plan')
        return _rescue(root, plan, name, cpus, interval_workers, phase, dependencies, protein_evidence)


def _rescue(root, plan, name, cpus, interval_workers, phase, dependencies, protein_evidence=None):
    if name not in plan["species"]:
        raise ValueError("Unknown rescue species")
    if phase not in {"all", "predict", "postprocess"}:
        raise ValueError("Unknown rescue phase: " + phase)
    request = plan['request']
    if phase != "all" and (request.get("admission_cache") or request.get("gemoma_jar")):
        raise ValueError("Split miniprot rescue does not support admission replay or GeMoMa")
    if name in request.get('native_genomewide_worker_imports', {}).get('workers', {}):
        import rescue_native_genomewide_reuse
        return rescue_native_genomewide_reuse.import_worker(root, plan, name, cpus, dependencies=dependencies)
    admission = request.get('admission_cache')
    revalidation_reason = request.get('native_genomewide_parent', {}).get('validated_reuse_unavailable')
    if admission and admission['contract'].get('scope') == 'oriongeno_additions':
        import rescue_oriongeno_admission
        return rescue_oriongeno_admission.extend_worker(root, plan, name, cpus, dependencies)
    if admission:
        import rescue_admission_replay
        parser_proof = None
        if admission.get('automatic'):
            import rescue_native_genomewide_reuse
            if admission['species'][name].get('model_store', {}).get('format') != rescue_admission_replay.store.FORMAT:
                revalidation_reason = 'Producer worker lacks a compact validated model store'
            elif admission['contract']['native_parser_equivalence_required']:
                from gene_model_catalog import indexed_genome

                verify_sources(plan, [name], ['genome', 'fasta', 'gff'])
                with indexed_genome(request['sources'][name]['genome']) as genome:
                    try:
                        parser_proof = rescue_native_genomewide_reuse.parser_equivalence(plan, name, genome)
                    except rescue_native_genomewide_reuse.IncompatibleEvidence as exc:
                        revalidation_reason = str(exc)
        if revalidation_reason is None:
            return rescue_admission_replay.rescue(root, plan, name, cpus, dependencies=dependencies,
                                                 parser_proof=parser_proof)
    native_available = name in (request.get('oriongeno') or {}).get('predictions', {})
    if phase == "all" and request.get('oriongeno_genomewide') and native_available and not (
            admission or request.get('gemoma_jar')):
        _rescue(root, plan, name, cpus, interval_workers, "predict", dependencies)
        phase = "postprocess"
    decision = (protein_policy.from_plan(request.get('protein_decision'), root, cpus, protein_evidence)
                if phase != 'predict' else None)
    storage = output_storage(plan)
    diagnostics = storage.get("diagnostics", "legacy")
    donors = [name, *plan["donors"][name]]
    if phase != "postprocess":
        for donor in donors:
            prepared(root, plan, donor, cpus=cpus)

    def current_key():
        return rescue_key(root, plan, name, dependency_snapshot=dependencies)

    score_checkpoint = (root / 'oriongeno_scores' / f'{name}.sqlite3'
                        if request.get('oriongeno_genomewide') and native_available and phase != 'predict' else None)
    prediction_stage = Path("miniprot_predictions") / name
    checkpoint = root / prediction_stage if phase == "postprocess" else None
    invalid_checkpoint = "Missing or invalid miniprot prediction checkpoint for " + name + "; run predict first"
    if checkpoint is not None:
        checkpoint_receipt_path = checkpoint / "receipt.json"
        try:
            checkpoint_sha256 = digest(checkpoint_receipt_path)
        except (FileNotFoundError, ValueError) as exc:
            raise ValueError(invalid_checkpoint) from exc
    key = current_key()
    source_proof = RescueSourceBatch(plan)
    search_proof = FreshDigestBatch()

    def check_sources():
        verify_sources(plan, [name], ["genome", "fasta", "gff"], verification=source_proof)

    check_sources()
    source = plan["request"]["sources"][name]
    params = parameters_for(plan["request"], name)
    review_targets = verify_model_repair_targets(plan).get(name, [])
    checkpoint_proof = {"receipt_sha256": checkpoint_sha256} if checkpoint is not None else None

    def build(tmp):
        native = bool(request.get("annevo") or request.get("oriongeno"))
        with contextlib.closing(DeferredPredictions(tmp, native=native)) as deferred:
            short_audit = []
            build_models(tmp, deferred, short_audit)
            if phase != "predict":
                short_cds.verify(params)
                short_cds.write(tmp, short_audit)

    def build_models(tmp, deferred, short_audit):
        from gene_model_catalog import indexed_genome
        expanded_genome_sha256 = None
        genomewide_audit = None
        if checkpoint is not None:
            try:
                copy_verified_comparison(checkpoint, tmp, key, hash_workers=cpus, receipt_sha256=checkpoint_sha256,
                                         share_checkpoint=True)
            except (FileNotFoundError, ValueError) as exc:
                raise ValueError(f"{invalid_checkpoint}: {exc}") from exc
            state = json.loads((tmp / PREDICTION_STATE).read_text())
            (tmp / PREDICTION_STATE).unlink()
            atomic_json(tmp / "miniprot_checkpoint.json", checkpoint_proof)
            # Avoid retaining a second multi-GB copy of the entire JSON text.
            candidate_regions = [] if state["empty"] else [
                {sys.intern(k): v for k, v in row.items()} for row in stream_json_array(tmp / "candidates.json")]
            extra_count = 0 if state["empty"] else state["additional_genome_queries"]
        else:
            atomic_json(tmp / SEARCH_CONTRACT_FILE, prediction_search_contract())
            candidate_regions = candidates(root, plan, name)
            additional, nomination = nominate_genome_only_candidates(root, plan, name, candidate_regions, params)
            candidate_regions.extend(additional)
            extra_count = len(additional)
            atomic_json(tmp / "genome_search_nomination.json", nomination)
        proteins = {donor: {i: seq for i, _, seq in fasta_records(root / "prepared" / donor / "genes.pep")}
                    for donor in donors}
        architecture_counts = defaultdict(int, state.get('architecture_counts', {}) if checkpoint else {})
        repair_targets = ([] if checkpoint is not None else
                          [*review_targets, *automatic_model_repair_targets(root, plan, name, proteins, params, architecture_counts)])
        empty = (state["empty"] if checkpoint is not None else
                 not candidate_regions and not repair_targets and not plan["request"].get("prediction_cache")
                 and not plan['request'].get('oriongeno_genomewide')
                 and not plan['request'].get('oriongeno_without_donor'))
        if empty:
            # No copy/index/predictor is needed, but invalid source annotations
            # must still fail. Stream contig lengths without materializing DNA.
            lengths = {}
            identifier = None
            with open_text(Path(source["genome"])) as handle:
                for line in handle:
                    if line.startswith(">"):
                        token = line[1:].split()
                        if not token or token[0] in lengths:
                            raise ValueError("FASTA index warning: missing or duplicate contig")
                        identifier = token[0]
                        lengths[identifier] = 0
                    elif line.strip():
                        if identifier is None:
                            raise ValueError("FASTA index warning: sequence before header")
                        lengths[identifier] += len(line.strip())
            with open_text(Path(source["gff"])) as handle:
                for line in handle:
                    if line.strip() == "##FASTA":
                        break
                    if line.startswith("#") or not line.strip():
                        continue
                    f = line.rstrip().split("\t")
                    if (len(f) == 9 and f[2] in {"gene", "mRNA", "transcript", "CDS"}
                            and (f[0] not in lengths or not 0 <= int(f[3]) - 1 < int(f[4]) <= lengths[f[0]])):
                        raise ValueError("Original annotation outside or absent from genome")
            if phase == "predict":
                atomic_json(tmp / PREDICTION_STATE, {"empty": True, "architecture_counts": architecture_counts})
                return
            atomic_json(tmp / "candidates.json", [])
            atomic_json(tmp / rescue_architecture.PUBLICATION, {"fission_paths": [], "prefilters": architecture_counts})
            atomic_json(tmp / "split_model_candidates.json", [])
            atomic_json(tmp / "model_repair_candidates.json", [])
            if diagnostics != "summary":
                rescue_diagnostics.write_table(tmp / rescue_diagnostics.detail_name("audit.tsv", diagnostics),
                                               rescue_diagnostics.AUDIT, ())
            write_rescue_models(tmp, [], source["genetic_code"], compact=storage["format"] == "compact",
                                diagnostics=diagnostics)
            return
        with open_text(Path(source["gff"])) as handle:
            existing = original_ownership(handle, attributes)
        placement_ownership = OwnershipIndex(existing)
        frozen_cache = plan["request"].get("prediction_cache")
        retained_paths = {}
        with indexed_genome(source["genome"]) as indexed:
            genome = GapCachedGenome(indexed)
            lengths = dict(zip(genome.references, genome.lengths, strict=True))
            positions = json.loads((root / "prepared" / name / "positions.json").read_text())
            for feature in chain(existing, positions):
                if (feature["seqid"] not in lengths or feature["start"] < 0
                        or feature["end"] <= feature["start"] or feature["end"] > lengths[feature["seqid"]]):
                    raise ValueError("Original annotation outside or absent from genome: " + str(feature))
            del positions
            for region in candidate_regions:
                if not region.get("genome_only"):
                    region["end"] = min(region["end"], genome.get_reference_length(region["seqid"]))
            cached = (verify_prediction_cache(frozen_cache["root"], root, plan, name, candidate_regions, params, frozen_cache)
                      if frozen_cache else None)
            if cached:
                retained_history = []
                retained_paths = read_retained_coding_paths(cached.directory, cached.frozen['receipt_sha256'],
                                                           verification=cached.batch, history_audit=retained_history)
                atomic_json(tmp / 'retained_annotation_sources.json', retained_history)
            cached_ids = cached.candidate_ids() if cached else set()
            cached_genome_ids = cached.genome_candidate_ids() if cached else set()
            if checkpoint is None:
                atomic_json(tmp / "candidates.json", candidate_regions)
            windows = defaultdict(list)
            if checkpoint is None:
                for region in candidate_regions:
                    if region.get("genome_only") or region["id"] in cached_ids:
                        continue
                    windows[(region["seqid"], region["start"], region["end"])].append(region)
            by_id = {r["id"]: r for r in candidate_regions}
            validated = []
            candidate_audits = CandidateAuditStore() if storage["format"] == "compact" and phase != "predict" else None

            def retain(model):
                return candidate_audits.compact(model) if candidate_audits is not None else model

            def retain_predictions(rows):
                if candidate_audits is None or request.get("gemoma_jar"):
                    validated.extend(map(retain, rows))
                else:
                    deferred.extend(validated, rows, candidate_audits)

            raw_validation = RawValidationMemo(validate_model, genome, source["genetic_code"], params,
                                               candidate_homology=homology_problems)
            import rescue_cached_validation
            def checked_prediction(model):
                evidence = model["evidence"]
                return rescue_cached_validation.checked_prediction(model, raw_validation, genome,
                    source['genetic_code'], params, proteins[evidence['donor']][evidence['query']],
                    engine=sys.modules[__name__])

            validation_runs = {}
            def check_predictions(models, search):
                audit = {}
                yield from rescue_cached_validation.validate_cached(
                    models, genome, source["genetic_code"], params, proteins, cpus, checked_prediction, audit)
                if audit["workers"] > 1:
                    validation_runs[search] = audit

            if checkpoint is None and storage["retain_search_inputs"]:
                write_local_search_inputs(tmp, windows, proteins, genome)
            predictions = search_intervals(tmp, windows, proteins, genome, source["genetic_code"],
                                           params["max_intron"], cpus, interval_workers,
                                           retain_inputs=storage["retain_search_inputs"],
                                           compact=storage["format"] == "compact" and not storage["retain_search_inputs"]) if checkpoint is None else ()
            if cached and checkpoint is None:
                # Native paths still require fresh nomination and donor proof.
                old_models = (model for model in cached.iter_models()
                              if not any(model.get('evidence', {}).get(e) for e in ('annevo', 'oriongeno')))
                cached_validation = {}
                retain_predictions(rescue_cached_validation.validate_cached(old_models, genome,
                    source['genetic_code'], params, proteins, cpus, checked_prediction, cached_validation))
                if revalidation_reason:
                    cached_validation.update(reuse='raw_prediction_cache', reason=revalidation_reason,
                                             source_receipt_sha256=cached.frozen['receipt_sha256'])
                atomic_json(tmp / 'cached_prediction_validation.json', cached_validation)
            for model in predictions:
                region = by_id[model["query"]]
                model["seqid"] = region["seqid"]
                model["cds"] = [[s + region["start"], e + region["start"], p] for s, e, p in model["cds"]]
                model["evidence"] = region
                model["search"] = "synteny_interval"
                retain_predictions((checked_prediction(model),))
            del predictions
            searched_local_windows = len(windows) if checkpoint is None else state["searched_local_windows"]
            del windows
            if checkpoint is not None:
                with gzip.open(tmp / LOCAL_VALIDATED, "rt") as handle:
                    if candidate_audits is None:
                        validated.extend(json.loads(line) for line in handle)
                    else:
                        retain_predictions(candidate_audits.read_local_checkpoint(handle, compact=False))
                (tmp / LOCAL_VALIDATED).unlink()

            rrna_pair = (rescue_rrna.rna.ScreenPair() if request.get("rrna") and
                         checkpoint is None and phase != "predict" else None)

            def unresolved_regions():
                preview = [{**m, "problems": list(m["problems"])} for m in validated]
                rescue_rrna.classify(request.get("rrna"), preview, tmp / "rrna_preview.tsv", pair=rrna_pair, cpus=cpus)
                reassess_unanchored_models(preview, params["unanchored_min_species"], ownership=placement_ownership)
                preview = consolidate(preview, existing, name, plan.get("nearest_references", {}).get(name, ()),
                                      retained_paths=retained_paths, params=params)
                resolved = {m["query"] for m in preview if m["status"] in {"accepted", "duplicate_support", "accepted_alternative_path"}}
                return [r for r in candidate_regions if r["id"] not in resolved]
            # A verified whole-genome cache already covers these queries,
            # including empty results. Without GeMoMa, this preview's unresolved
            # set is immediately filtered to empty and has no consumer.
            fully_cached_genome = cached is not None and all(r["id"] in cached_genome_ids for r in candidate_regions)
            unresolved = ([] if checkpoint is not None or (fully_cached_genome and not plan["request"]["gemoma_jar"])
                          else unresolved_regions())
            # Old local-search coverage and old whole-genome coverage are
            # separate, because acceptance can change under the new policy.
            unresolved = [r for r in unresolved if r["id"] not in cached_genome_ids]
            searched_genome_ids = set(cached_genome_ids)
            if params["genome_fallback"] and unresolved:
                if storage["retain_search_inputs"]:
                    with (tmp / "unresolved.fa").open("w") as out:
                        for r in unresolved:
                            out.write(f">{r['id']}\n{proteins[r['donor']][r['query']]}\n")
                representatives = write_unique_queries(unresolved, proteins, tmp / "unresolved.unique.fa")
                write_genome_records(tmp, unresolved, representatives, proteins)
                write_tsv(tmp / "genome_prediction_query_mapping.tsv", ("candidate", "representative"), representatives.items())
                searched_genome_ids.update(representatives)
                reuse = None
                if frozen_search := request.get("screened_search_cache"):
                    reuse = reuse_screened_search(plan, name, tmp, cpus, search_proof)
                    atomic_json(tmp / "miniprot_search_reuse.json", {
                        "schema": 1, "status": reuse, "source_receipt_sha256": frozen_search["receipts"].get(name),
                    })
                if reuse != "reused":
                    (tmp / "genome.fa").symlink_to(os.fsdecode(genome.filename))
                    index_cmd, search_cmd = genome_search_commands(tmp, source["genetic_code"], cpus, params["max_intron"])
                    run(index_cmd, tmp, "miniprot_index")
                    run(search_cmd, tmp, "miniprot_genome", tmp / "genome.unique.gff")
            if phase == "predict":
                targeted = search_model_repair_targets(tmp, repair_targets, existing, placement_ownership, proteins,
                                                        genome, source["genetic_code"], params, cpus,
                                                        cached=cached, counts=architecture_counts)
                atomic_json(tmp / TARGETED_VALIDATED, targeted)
                with gzip.open(tmp / LOCAL_VALIDATED, "wt", compresslevel=1) as handle:
                    for model in validated:
                        write_record(handle, model)
                atomic_json(tmp / PREDICTION_STATE, {"empty": False, "architecture_counts": architecture_counts,
                                                     "searched_local_windows": searched_local_windows,
                                                     "additional_genome_queries": extra_count,
                                                     "local_validation_memo": raw_validation.diagnostics()})
                (tmp / "genome.mpi").unlink(missing_ok=True)
                (tmp / "genome.fa").unlink(missing_ok=True)
                if not storage["retain_search_inputs"]:
                    (tmp / "unresolved.unique.fa").unlink(missing_ok=True)
                if cached:
                    cached.check()
                return
            if (tmp / "genome.unique.gff").is_file():
                if checkpoint is not None:
                    representatives = genome_aliases(tmp)
                    searched_genome_ids.update(representatives)
                if storage["retain_search_inputs"]:
                    expand_miniprot_queries(tmp / "genome.unique.gff", tmp / "genome.gff", representatives)
                expanded_digest = hashlib.sha256()
                def hashed_expansion():
                    for line in expand_miniprot_lines(tmp / "genome.unique.gff", representatives):
                        expanded_digest.update(line.encode())
                        yield line
                def genome_predictions():
                    for model in iter_miniprot(hashed_expansion()):
                        model["evidence"] = by_id[model["query"]]
                        model["search"] = "genome_fallback"
                        yield model
                checked = check_predictions(genome_predictions(), "genome_fallback")
                retain_predictions(rescue_cached_validation.share_validated_sequences(checked))
                expanded_genome_sha256 = expanded_digest.hexdigest()
                # Only optional GeMoMa consumes unresolved after genome search;
                # final placement and coding-path admission still run below.
                if plan["request"]["gemoma_jar"]:
                    unresolved = unresolved_regions()
            if plan["request"]["gemoma_jar"] and unresolved:
                # Selected transcript IDs and target coordinates constrain the
                # optional refinement. Predictions still pass the same QC.
                gemoma_regions = [r for r in unresolved if not r.get("genome_only")]
                if gemoma_regions:
                    if not (tmp / "genome.fa").exists():
                        (tmp / "genome.fa").symlink_to(os.fsdecode(genome.filename))
                    refine_gemoma(tmp, root, plan, source, gemoma_regions, genome, validated, cpus)
            # Finish current transfer searches before reconstructing missing
            # history, so a fresh mapping keeps its predictor provenance and
            # does not acquire a redundant history-derived candidate.
            historical, historical_audit = revalidate_retained_coding_paths(
                retained_paths, validated, genome, source['genetic_code'], params, proteins, name)
            validated.extend(historical)
            atomic_json(tmp / 'retained_path_revalidation.json', historical_audit)
            # Boundary alternatives have already passed strict genomic QC.
            # Revalidate their donor proof, then let the same final locus rules
            # choose a reproducible representative while retaining all paths.
            boundary_models = []
            for model in validated:
                if candidate_audits is not None:
                    model = candidate_audits.boundary_source(model)
                    if model is None:
                        continue
                evidence = model['evidence']
                boundary_models.extend(retain(check_interval(candidate)) for candidate in validated_boundary_candidates(
                    model, genome, source['genetic_code'], params,
                    proteins[evidence['donor']][evidence['query']], validate_model))
            validated.extend(boundary_models)
            del historical, boundary_models
            for engine in (e for e in ('annevo', 'oriongeno') if plan['request'].get(e)):
                import annevo_gene_models
                bounded_regions = [r for r in candidate_regions if not r.get('genome_only')]
                placements = set()
                for model in validated:
                    evidence = model['evidence']
                    if not evidence.get('genome_only') or not model['cds']:
                        continue
                    a, b = min(x[0] for x in model['cds']), max(x[1] for x in model['cds'])
                    placement_key = (model['query'], model['seqid'], a, b)
                    if placement_key in placements or b - a > params['max_interval']:
                        continue
                    placements.add(placement_key)
                    padding = params['terminal_max_extension']
                    bounded_regions.append({**evidence, 'annevo_bounded_placement': True, 'seqid': model['seqid'],
                                            'start': max(0, a - padding),
                                            'end': min(genome.get_reference_length(model['seqid']), b + padding)})
                native_models, annevo_audit = annevo_gene_models.nominate(
                    plan['request'][engine], name, bounded_regions, proteins, genome, params, cpus=cpus, engine=engine)
                native_checked = list(check_predictions(native_models, engine))
                del native_models
                annevo_gene_models.confirm_transferred_structure(native_checked, validated)
                validated.extend(native_checked)
                del native_checked, bounded_regions, placements
                atomic_json(tmp / (engine + '_candidates.json'), annevo_audit)
            if plan['request'].get('oriongeno_genomewide'):
                import rescue_native_genomewide
                require_same_key(rescue_native_genomewide.CONTRACT, plan['request']['oriongeno_genomewide'])

                native_cds = {}
                def compact_native_prediction(model, checked):
                    raw = checked['raw_prediction']
                    if checked['evidence'] is model['evidence']:
                        # This input owns its evidence. Both records already
                        # share nested structure support, which is filled below.
                        raw['evidence'] = checked['evidence']
                    # After native validation, neither path changes the CDS
                    # coordinates. Keep distinct paths when QC changed them.
                    transcript = model['evidence']['oriongeno']['native_transcript_id']
                    raw['cds'] = native_cds.setdefault(transcript, raw['cds'])
                    if raw['cds'] == checked['cds']:
                        checked['cds'] = raw['cds']
                    return checked

                def run_native_search(queries, subjects, directory, threads):
                    def search_guard():
                        require_same_key(key, current_key())
                        check_sources()

                    rescue_native_genomewide.run_verified_protein_search(
                        root, key, request['oriongeno'], name, search_guard, queries, subjects, directory, threads)

                native_validation = {}
                scoring_cpus, worker_budget = rescue_cached_validation.native_worker_allocation(cpus)

                def validate_native_models(models):
                    for raw, checked in rescue_cached_validation.validate_native(
                            models, genome, source["genetic_code"], params, proteins, cpus,
                            raw_validation, native_validation, budget=worker_budget):
                        yield compact_native_prediction(raw, checked)

                native_checked, genomewide_audit = rescue_native_genomewide.nominate(
                    request['oriongeno'], name, proteins, genome, placement_ownership,
                    params, tmp, cpus=cpus, search=run_native_search, validate_many=validate_native_models,
                    scoring_cpus=scoring_cpus, worker_budget=worker_budget,
                    score_checkpoint=score_checkpoint, score_checkpoint_key=key)
                genomewide_audit['validation'] = native_validation
                transferred = rescue_native_genomewide.transfer_structure(
                    native_checked, proteins, genome, source['genetic_code'], params, tmp, cpus=cpus)
                transferred_checked = list(check_predictions(transferred, "oriongeno_genomewide_transfer"))
                annevo_gene_models.confirm_transferred_structure(native_checked, chain(validated, transferred_checked))
                validated.extend(transferred_checked)
                validated.extend(native_checked)
                del native_checked, transferred, transferred_checked
            if cached:
                cached.check()
            if searched_genome_ids:
                covered = (r for r in candidate_regions if r["id"] in searched_genome_ids)
                coverage_fasta = tmp / "genome.covered.unique.fa" if storage["retain_search_inputs"] else None
                coverage_mapping = write_unique_queries(covered, proteins, coverage_fasta)
                write_tsv(tmp / "genome_query_mapping.tsv", ("candidate", "representative"), coverage_mapping.items())
            memo = raw_validation.diagnostics()
            if checkpoint is not None:
                memo["checkpoint_local_validation"] = state["local_validation_memo"]
            if validation_runs:
                memo["parallel_validation"] = validation_runs
            atomic_json(tmp / "raw_validation_memo.json", memo)
            rescue_rrna.classify(request.get("rrna"), validated, tmp / "rrna_candidates.tsv", pair=rrna_pair, cpus=cpus)
            rrna_pair = None
            placement = reassess_unanchored_models(validated, params["unanchored_min_species"], ownership=placement_ownership)
            models = consolidate(validated, existing, name, plan.get("nearest_references", {}).get(name, ()),
                                 retained_paths=retained_paths, params=params, short_audit=short_audit)
            if request.get('oriongeno_without_donor'):
                import rescue_oriongeno_admission
                require_same_key(rescue_oriongeno_admission.contract(), request['oriongeno_without_donor'])
                standalone = rescue_oriongeno_admission.admit(
                    request['oriongeno'], name, genome, source['genetic_code'], params, placement_ownership, models,
                    short_audit=short_audit, rrna=request.get("rrna"), workdir=tmp, cpus=cpus)
                atomic_json(tmp / rescue_oriongeno_admission.AUDIT, standalone)
            if checkpoint is None:
                targeted = search_model_repair_targets(tmp, repair_targets, existing, placement_ownership, proteins,
                                                        genome, source["genetic_code"], params, cpus,
                                                        cached=cached, counts=architecture_counts)
            else:
                targeted = json.loads((tmp / TARGETED_VALIDATED).read_text())
                (tmp / TARGETED_VALIDATED).unlink()
            rescue_rrna.classify(request.get("rrna"), targeted, tmp / "rrna_targeted.tsv", cpus=cpus)
            publish_projections(tmp, models, targeted, placement_ownership, name, genome, source,
                                params, proteins, architecture_counts)
            verify_model_repair_targets(plan)
        # Recheck sources before publication, including the target genome.
        check_sources()
        if genomewide_audit is not None:
            atomic_json(tmp / 'oriongeno_genomewide.json', rescue_native_genomewide.finish_audit(genomewide_audit, models))
        if decision is not None:
            protein_policy.filter_models(decision, models, source['genetic_code'], name,
                                         plan.get('nearest_references', {}).get(name, ()), params, short_audit, tmp)
        atomic_json(tmp / "placement_audit.json", placement)
        atomic_json(tmp / "search_inputs.json", {
            "schema": 1, "plan_sha256": plan_digest(root, plan),
            "source_files": {source[k]: plan["request"]["files"][source[k]] for k in ("genome", "fasta", "gff")},
            "prepared_receipts": {donor: digest(root / "prepared" / donor / "receipt.json") for donor in donors},
            "retained_search_inputs": storage["retain_search_inputs"],
            "local_records": LOCAL_RECORDS if (tmp / LOCAL_RECORDS).exists() else None,
            "expanded_genome_gff_sha256": expanded_genome_sha256,
            "prediction_search_contract": prediction_search_contract(),
            "prediction_cache": plan["request"].get("prediction_cache"),
        })
        atomic_json(tmp / "prediction_reuse.json", {"cached_local_queries": len(cached_ids),
                    "cached_genome_queries": len(cached_genome_ids),
                    "searched_local_windows": searched_local_windows,
                    "additional_genome_queries": extra_count, "all_queries": len(candidate_regions),
                    "search_contract": prediction_search_contract(),
                    "cached_search_contract": cached.search_contract if cached else None,
                    "cached_local_search_compatible": cached.local_search_compatible if cached else None,
                    "cached_genome_search_compatible": cached.genome_search_compatible if cached else None})
        detected = deferred.detected
        detected.update(m["query"] for m in validated)
        unresolved_count = 0

        def unresolved_rows():
            nonlocal unresolved_count
            for row in candidate_regions:
                if row["id"] not in detected:
                    unresolved_count += 1
                    yield row["id"], row["query"]

        missing = unresolved_rows()
        if diagnostics == "summary":
            first = next(missing, None)
            if first is not None:
                rescue_diagnostics.write_table(tmp / rescue_diagnostics.UNRESOLVED, ("candidate", "donor_gene"),
                                               chain((first,), missing))
        else:
            audit_rows = chain(map(rescue_diagnostics.audit_row, deferred.merge(iter(models), placement_ownership)),
                               (rescue_diagnostics.unresolved_row(*row) for row in missing))
            if diagnostics == "legacy":
                # Preserve exact tabular bytes for older frozen plans.
                write_tsv(tmp / "audit.tsv", rescue_diagnostics.AUDIT, audit_rows)
            else:
                rescue_diagnostics.write_table(tmp / "audit.tsv.gz", rescue_diagnostics.AUDIT, audit_rows)
        detected.clear()
        if storage["format"] == "compact":
            # Larger streams amortize the higher encoding process count.
            packing_workers = min(cpus, 8 if len(models) + deferred.count >= 1_000_000 else 4)
            # The audit was the final reader of the in-memory candidate list.
            # Release each record as its compact publication is written.
            models.reverse()

            def release_models():
                while models:
                    yield models.pop()

            write_rescue_models(tmp, deferred.merge(release_models(), placement_ownership),
                                source["genetic_code"], compact=True,
                                publication_workers=min(cpus, 4), packing_workers=packing_workers,
                                diagnostics=diagnostics, unresolved_count=unresolved_count,
                                candidate_audits=candidate_audits)
        else:
            write_rescue_models(tmp, models, source["genetic_code"], compact=False,
                                diagnostics=diagnostics, unresolved_count=unresolved_count)
        # Huge indexes are execution scratch, not reusable unverified outputs.
        (tmp / "genome.mpi").unlink(missing_ok=True)
        (tmp / "genome.fa").unlink(missing_ok=True)
        if not storage["retain_search_inputs"]:
            (tmp / "unresolved.unique.fa").unlink(missing_ok=True)
            (tmp / "genome.covered.unique.fa").unlink(missing_ok=True)
    def check_dependencies():
        try:
            dependencies.check_all()
        except ReceiptChanged as exc:
            raise ValueError("Stage dependencies changed during execution; retry after they are complete") from exc

    def guard():
        if decision is not None:
            decision.check()
        check_dependencies()
        require_same_key(key, current_key())
        check_sources()
        search_proof.check()
        verify_model_repair_targets(plan)
        if checkpoint is not None:
            require_same_key(checkpoint_sha256, digest(checkpoint_receipt_path))

    relative = prediction_stage if phase == "predict" else Path("rescued") / name
    def matches_checkpoint(directory):
        proof = directory / "miniprot_checkpoint.json"
        if not proof.is_file() or json.loads(proof.read_text()) != checkpoint_proof:
            return False
        if not verified(checkpoint, key, hash_workers=cpus):
            raise ValueError(invalid_checkpoint)
        require_same_key(checkpoint_sha256, digest(checkpoint_receipt_path))
        return True

    def publication_guard():
        check_dependencies()
        source_proof.check()
        search_proof.check()
        if checkpoint is not None:
            require_same_key(checkpoint_sha256, digest(checkpoint_receipt_path))

    result = stage(root, relative, key, build, guard, hash_workers=cpus,
                   publication_guard=publication_guard,
                   reuse=matches_checkpoint if checkpoint is not None else None)
    if score_checkpoint is not None:
        score_checkpoint.unlink(missing_ok=True)
    return result


def read_retained_coding_paths(directory, expected_receipt_sha256, *, verification=None,
                              history_audit=None, _ancestors=()):
    """Read prior annotations separately from the pristine prediction cache.

    The caller must first prove compatible source genomes and donor inputs.
    Available, genome-compatible cache ancestors are followed through their
    frozen plan and worker-receipt identities. This records existing annotation,
    not reusable QC or donor corroboration.
    A current candidate still has to pass every structural/homology gate and
    match the same genomic CDS and exact nucleotide sequence.
    """
    directory = Path(directory)
    identity = directory.resolve()
    if identity in _ancestors or len(_ancestors) >= 64:
        raise ValueError('Cyclic or excessive previous-annotation cache history')
    if digest(directory / 'receipt.json') != expected_receipt_sha256:
        raise ValueError('Previous annotation receipt differs from verified prediction cache')
    key = frozen_model_store_key(directory, kind='accepted')
    if key['producer_receipt_sha256'] != expected_receipt_sha256:
        raise ValueError('Previous annotation generation changed')
    batch = verification if verification is not None else FreshDigestBatch()
    expected = {str(directory / member): sha for member, sha in key['files'].items()}
    expected[str(directory / 'receipt.json')] = expected_receipt_sha256
    if batch.read(expected) != expected:
        raise ValueError('Previous annotation content changed')
    result = {}
    for model in iter_accepted_models(directory, frozen_key=key, verification=batch):
        for path in [model, *model.get('alternative_coding_paths', ())]:
            if not path.get('sequence') or path.get('problems'):
                raise ValueError('Previous accepted coding path lacks an intact sequence')
            if path.get('evidence', {}).get('admission_basis') == 'oriongeno_without_donor':
                # Repeat the native-only decision under the new frozen policy.
                continue
            shape = coding_shape(path)
            sequence_sha256 = hashlib.sha256(path['sequence'].encode()).hexdigest()
            if shape in result and result[shape]['sequence_sha256'] != sequence_sha256:
                raise ValueError('Previous annotations disagree on genomic CDS sequence')
            result.setdefault(shape, {'sequence_sha256': sequence_sha256, 'source_directory': str(directory),
                                     'producer_receipt_sha256': expected_receipt_sha256, 'model_ids': [],
                                     'history_depth': len(_ancestors), 'donor_queries': [],
                                     'locus_model_ids': [], 'primary_model_ids': []})
            result[shape]['model_ids'].append(path['model_id'])
            if model['model_id'] not in result[shape]['locus_model_ids']:
                result[shape]['locus_model_ids'].append(model['model_id'])
            if path is model and model['model_id'] not in result[shape]['primary_model_ids']:
                result[shape]['primary_model_ids'].append(model['model_id'])
            for evidence in path.get('support') or [path.get('evidence', {})]:
                pair = [evidence.get('donor'), evidence.get('query')]
                if all(isinstance(value, str) and value for value in pair) and pair not in result[shape]['donor_queries']:
                    result[shape]['donor_queries'].append(pair)
    if history_audit is not None:
        history_audit.append({'directory': str(directory), 'receipt_sha256': expected_receipt_sha256,
                              'status': 'verified', 'accepted_coding_paths': len(result)})
    # A standalone publication has no discoverable workflow ancestry. Its
    # explicitly bound accepted view remains usable through the existing API.
    root = directory.parent.parent
    plan_path = root / 'plan.json'
    if directory.parent.name == 'rescued' and plan_path.is_file():
        receipt = json.loads((directory / 'receipt.json').read_text())
        plan_sha = receipt['key'].get('plan')
        if plan_sha is None:
            # Generic/legacy model-store receipts need not describe a workflow
            # plan. Nearby unbound metadata cannot extend their trusted scope.
            if history_audit is not None:
                history_audit.append({'directory': str(directory), 'status': 'unbound_plan_history'})
            batch.check()
            return result
        expected_plan = {str(plan_path): plan_sha}
        if not plan_sha or batch.read(expected_plan) != expected_plan:
            raise ValueError('Previous annotation is not bound to its producer plan')
        plan = json.loads(plan_path.read_text())
        cache = plan.get('request', {}).get('prediction_cache')
        name = directory.name
        if cache and name in cache.get('species', {}):
            parent_root = Path(cache['root'])
            if not parent_root.is_absolute():
                parent_root = root / parent_root
            parent = parent_root / 'rescued' / name
            if parent.resolve() in (*_ancestors, identity):
                raise ValueError('Cyclic or excessive previous-annotation cache history')
            parent_plan_path = parent_root / 'plan.json'
            unavailable = not parent_plan_path.is_file() or not (parent / 'receipt.json').is_file()
            if unavailable:
                if history_audit is not None:
                    history_audit.append({'directory': str(parent), 'status': 'unavailable_history'})
            else:
                expected_parent = {str(parent_plan_path): cache['plan_sha256'],
                                   str(parent / 'receipt.json'): cache['species'][name]['receipt_sha256']}
                if batch.read(expected_parent) != expected_parent:
                    raise ValueError('Previous annotation cache history changed')
                parent_plan = json.loads(parent_plan_path.read_text())

                def genome_sha(value):
                    request = value.get('request', {})
                    genome = request.get('sources', {}).get(name, {}).get('genome')
                    return request.get('files', {}).get(genome)
                genome = genome_sha(plan)
                if genome is not None and genome == genome_sha(parent_plan):
                    previous = read_retained_coding_paths(
                        parent, cache['species'][name]['receipt_sha256'], verification=batch,
                        history_audit=history_audit, _ancestors=(*_ancestors, identity))
                    for shape, source in previous.items():
                        if shape in result and result[shape]['sequence_sha256'] != source['sequence_sha256']:
                            raise ValueError('Previous annotations disagree on genomic CDS sequence')
                        # The closest producer owns the recorded model IDs.
                        # An older copy supplies no extra donor corroboration.
                        result.setdefault(shape, source)
                elif history_audit is not None:
                    history_audit.append({'directory': str(parent), 'status': 'incompatible_genome_history'})
    batch.check()
    return result


def revalidate_retained_coding_paths(retained_paths, current, genome, code, params, proteins, species):
    """Recover a verified annotation path missing from current valid predictions.

    Historical coordinates nominate a fixed CDS, never a boundary search or
    cached alignment. Reconstruct it from the current genome and require exact
    DNA, the current strict validator, and a fresh alignment to an available
    current donor. Ordinary ownership and competition still run afterwards.
    """
    if not retained_paths:
        return [], {'schema': 1, 'missing_valid_prediction_paths': 0, 'rows': []}
    from Bio.Align import PairwiseAligner

    placement = {'unanchored_genome_search', 'outside_expected_synteny_interval'}
    present = {coding_shape(model) for model in current if not set(model.get('problems', ())) - placement
               and model.get('sequence') and coding_shape(model) in retained_paths
               and hashlib.sha256(model['sequence'].encode()).hexdigest()
               == retained_paths[coding_shape(model)]['sequence_sha256']}
    result, audit = [], []
    for shape, previous in retained_paths.items():
        if shape in present:
            continue
        seqid, strand, blocks = shape
        entry = {'shape': shape, 'previous_annotation': previous, 'donor_assessments': [], 'emitted': 0}
        audit.append(entry)
        base = {'seqid': seqid, 'strand': strand, 'cds': [list(block) for block in blocks],
                'frameshift': False, 'coverage': 1.0, 'identity': 1.0}
        structural = validate_model(base, genome, code, params)
        if structural['problems'] or coding_shape(structural) != shape:
            entry['reasons'] = structural['problems'] or ['changed_coding_boundaries']
            continue
        if hashlib.sha256(structural['sequence'].encode()).hexdigest() != previous['sequence_sha256']:
            entry['reasons'] = ['previous_annotation_sequence_changed']
            continue
        protein = str(Seq(structural['sequence']).translate(table=code)).removesuffix('*')
        for donor, query in sorted({tuple(pair) for pair in previous.get('donor_queries', ())}):
            assessment = {'donor': donor, 'query': query}
            entry['donor_assessments'].append(assessment)
            donor_protein = proteins.get(donor, {}).get(query, '').upper().removesuffix('*')
            # Aligned X in a current donor counts as a mismatch to the unambiguous
            # target protein. It cannot supply identity or relax target DNA QC.
            if not donor_protein or set(donor_protein) - set('ACDEFGHIKLMNPQRSTVWYX'):
                assessment['reasons'] = ['current_donor_unavailable_or_ambiguous']
                continue
            if len(protein) * len(donor_protein) > params.get('terminal_max_alignment_cells', 25_000_000):
                assessment['reasons'] = ['alignment_cell_budget_exceeded']
                continue
            translated = protein
            if structural['sequence'][:3] in CodonTable.unambiguous_dna_by_id[code].start_codons and donor_protein.startswith('M'):
                translated = 'M' + translated[1:]
            aligner = PairwiseAligner(mode='global', match_score=2, mismatch_score=-1,
                                     open_gap_score=-5, extend_gap_score=-.5)
            # The genomic path is fixed. One optimal alignment establishes
            # homology; tied tracebacks do not propose different CDS boundaries.
            alignment = aligner.align(translated, donor_protein)[0]
            pairs = [(int(a + offset), int(c + offset))
                     for (a, b), (c, _) in zip(*alignment.aligned, strict=True)
                     for offset in range(int(b - a))]
            if not pairs:
                assessment['reasons'] = ['no_aligned_residues']
                continue
            coverage = len(pairs) / len(donor_protein)
            identity = sum(translated[a] == donor_protein[b] for a, b in pairs) / max(1, len(pairs))
            problems = homology_problems(coverage, identity, params)
            assessment.update(coverage=coverage, identity=identity, reasons=problems)
            if problems:
                continue
            token = 'history_' + hashlib.sha256(repr((shape, donor, query)).encode()).hexdigest()[:20]
            evidence = {'id': token, 'target': species, 'donor': donor, 'query': query, 'genome_only': True,
                        'retained_annotation_candidate': True}
            candidate = {**base, 'query': token, 'id': token, 'search': 'retained_annotation_revalidation',
                         'coverage': coverage, 'identity': identity, 'evidence': evidence,
                         'query_start': min(b for _, b in pairs), 'query_end': max(b for _, b in pairs) + 1,
                         'query_length': len(donor_protein), 'retained_path_revalidation': {
                             'basis': 'fixed_genomic_cds_current_donor_alignment', 'previous_annotation': previous},
                         'partial_evidence': {'partial': False}}
            checked = validate_model(candidate, genome, code, params)
            if checked['problems'] or coding_shape(checked) != shape or checked['sequence'] != structural['sequence']:
                raise ValueError('Historical path changed during current revalidation')
            result.append(check_interval(checked))
            entry['emitted'] += 1
    return result, {'schema': 1, 'missing_valid_prediction_paths': len(audit), 'rows': audit}


def _split_model_geometry(model, ownership):
    """Find consecutive coding owners covering distinct parts of one path."""
    owners = ownership.overlapping(model)
    if (len(owners) < 2
            or any(owner['strand'] != model['strand'] or not owner.get('cds') for owner in owners)):
        return [], []
    bounds = []
    evidence = []
    length = sum(end - start for start, end, _ in model['cds'])
    for owner in owners:
        union = []
        for start, end in sorted(owner['cds']):
            if union and start <= union[-1][1]:
                union[-1][1] = max(end, union[-1][1])
            else:
                union.append([start, end])
        bases = sum(end - start for start, end in union)
        overlap = sum(max(0, min(end, b) - max(start, a))
                      for start, end in union for a, b, _ in model['cds'])
        if 3 * overlap < 2 * bases or (len(owners) == 2 and 5 * overlap < length):
            return [], []
        bounds.append((union[0][0], union[-1][1]))
        evidence.append({'gene_id': owner['gene_id'], 'cds_bases': bases, 'overlap_bases': overlap})
    if 4 * sum(row['overlap_bases'] for row in evidence) < 3 * length:
        return [], []
    owner_ids = {row['gene_id'] for row in evidence}
    bounds.sort()
    gaps = []
    for (_, left_end), (right_start, _) in zip(bounds, bounds[1:], strict=False):
        if left_end > right_start:
            return [], []
        if left_end < right_start:
            gap = {**model, 'start': left_end, 'end': right_start, 'cds': [[left_end, right_start]]}
            if any(owner['gene_id'] not in owner_ids for owner in ownership.overlapping(gap)):
                return [], []
            gaps.append((left_end, right_start))
    return sorted(evidence, key=lambda row: row['gene_id']), gaps


def split_model_geometry(model, ownership):
    return _split_model_geometry(model, ownership)[0]


def splice_retained_split_model_gaps(model, gaps, genome, code, params):
    """Test exact inter-fragment boundaries inside predicted coding exons."""
    blocks, gap_index = [], 0
    for start, end, _ in sorted(model['cds']):
        while gap_index < len(gaps) and gaps[gap_index][1] < end:
            left, right = gaps[gap_index]
            gap_index += 1
            if start < left:
                blocks.append([start, left, 0])
                start = right
        blocks.append([start, end, 0])
    if len(blocks) == len(model['cds']):
        return None
    blocks = coding_phases(sorted(blocks, reverse=model['strand'] == '-'))
    checked = validate_model({**model, 'cds': blocks}, genome, code, params)
    if checked['problems'] or checked['cds'] != blocks:
        return None
    return checked


def split_model_splice_support(original, spliced, donor, params):
    """Require a better complete alignment with no loss of donor coverage."""
    donor = donor.upper().removesuffix('*')
    if not donor or set(donor) - set('ACDEFGHIKLMNPQRSTVWYX'):
        return None
    if donor.startswith('M'):
        original, spliced = 'M' + original[1:], 'M' + spliced[1:]
    overhang = params.get('terminal_max_unaligned_c_overhang', 2)
    before, error = complete_donor_alignment(original, donor, params, overhang)
    if error:
        return None
    after, error = complete_donor_alignment(spliced, donor, params, overhang)
    margin = params.get('terminal_minimum_margin', .02)
    if error or after['coverage'] < before['coverage'] or after['score'] - before['score'] <= margin:
        return None
    return before, after


def publish_projections(tmp, models, targeted, ownership, name, genome, source, params, proteins, counts):
    """The local review search never contributes to missing-gene admission."""
    joins = split_model_candidates(chain(models, targeted), ownership, name, genome=genome,
                                   code=source["genetic_code"], params=params, proteins=proteins)
    pieces = rescue_architecture.fission_paths(chain(models, targeted), name, ownership, counts=counts)
    rescue_architecture.mark_copy_conflicts([*pieces, *joins])
    counts['merge_candidates'] = len(joins)
    counts['fission_paths'] = len(pieces)
    counts['merge_candidates_below_two_species'] = sum(
        len({h['donor'] for h in row['support']} - {name}) < 2 for row in joins)
    atomic_json(tmp / "split_model_candidates.json", joins)
    atomic_json(tmp / rescue_architecture.PUBLICATION, {"fission_paths": pieces, "prefilters": counts})
    atomic_json(tmp / "model_repair_candidates.json", model_repair_candidates(
        chain(models, targeted), ownership, name, source["gff"]))


def split_model_candidates(models, ownership, species, *, genome=None, code=1, params=None, proteins=None):
    """Publish reviewed-merge candidates separately from automatic rescue."""
    candidates = {}
    paths = {}
    for model in models:
        if len(model.get('revision_owner_ids', [])) < 2 or not model.get('sequence'):
            continue
        evidence = model['evidence']
        support = rescue_architecture.projection_support(evidence, model)
        if not support:
            continue
        support['projection_origin'] = rescue_architecture.merge_projection_origin(model)
        if model.get('search') == 'gemoma':
            support['predictor'] = 'gemoma'
        shape = coding_shape(model)
        if shape not in paths:
            geometry, gaps = _split_model_geometry(model, ownership)
            spliced = splice_retained_split_model_gaps(model, gaps, genome, code, params) if genome is not None and gaps else None
            translations = (tuple(str(Seq(path['sequence']).translate(table=code)).removesuffix('*')
                                  for path in (model, spliced)) if spliced else ())
            paths[shape] = model['sequence'], geometry, spliced, translations, {}
        sequence, geometry, spliced, translations, alignments = paths[shape]
        if not geometry:
            continue
        if model['sequence'] != sequence:
            raise ValueError('Inconsistent CDS for split model path: ' + str(shape))
        if spliced is not None:
            donor = proteins[evidence['donor']][evidence['query']]
            if donor not in alignments:
                alignments[donor] = split_model_splice_support(*translations, donor, params)
            alignment = alignments[donor]
            if alignment is not None:
                before, after = alignment
                support.update(coverage=after['coverage'], identity=after['identity'],
                               splice_revalidation={'original_cds': model['cds'],
                                                    'original_alignment': before, 'spliced_alignment': after})
                model, shape = spliced, coding_shape(spliced)
        key = (shape, tuple(row['gene_id'] for row in geometry))
        identifier = species + '_ggmerge_' + hashlib.sha256(repr(key).encode()).hexdigest()[:16]
        sequence_hash = hashlib.sha256(model['sequence'].encode()).hexdigest()
        candidate = candidates.setdefault(identifier, {
            'candidate_id': identifier, 'seqid': model['seqid'], 'strand': model['strand'],
            'cds': model['cds'], 'owner_overlap': geometry,
            'cds_sha256': sequence_hash, 'support': [],
        })
        if candidate['cds_sha256'] != sequence_hash:
            raise ValueError('Inconsistent CDS for split model candidate: ' + identifier)
        if support not in candidate['support']:
            candidate['support'].append(support)
    for candidate in candidates.values():
        candidate['support'].sort(key=lambda row: (row['donor'], row['query'], -row['coverage'],
                                                   -row['identity'], row['flags'],
                                                   row.get('splice_revalidation', {}).get('original_cds', []),
                                                   row['projection_origin'], row.get('ambiguous_projection', False)))
    return [candidates[identifier] for identifier in sorted(candidates)]


def read_model_repair_targets(path, sources):
    rows = table(path)
    required = {'species', 'gene_id', 'donor', 'query'}
    seen, by_species = set(), defaultdict(list)
    if not rows:
        raise ValueError('Model repair target TSV is empty')
    for row in rows:
        if set(row) != required or not all(row.values()):
            raise ValueError('Model repair targets require species, gene_id, donor and query columns')
        key = tuple(row[field] for field in sorted(required))
        if key in seen or row['species'] not in sources or row['donor'] not in sources:
            raise ValueError('Duplicate or unknown-species model repair target: ' + str(key))
        seen.add(key)
        by_species[row['species']].append(row)
    return dict(by_species)


def verify_model_repair_targets(plan):
    review = plan['request'].get('model_repair_targets')
    if review is None:
        return {}
    path = review['path']
    if digest(path) != plan['request']['files'][path]:
        raise ValueError('Frozen model repair target table changed')
    return review['by_species']


def automatic_model_repair_targets(root, plan, species, proteins, params, counts=None):
    """Use existing anchors and protein comparisons to revisit clearly shorter CDSs."""
    counts = defaultdict(int) if counts is None else counts
    architecture = defaultdict(dict)
    candidates, terminals, unplaced = defaultdict(list), defaultdict(list), defaultdict(list)
    donors = plan['donors'][species]
    if len(donors) < 2:
        return []
    locus_ids = {row['jcvi_id']: row['locus_id'] for row in table(root / 'prepared' / species / 'genes.id_map.tsv')
                 if row['status'] == 'selected'}
    target_lengths = {query: len(sequence) for query, sequence in proteins[species].items()}
    for job in plan['synteny_jobs']:
        a, b = job['a'], job['b']
        if a == b or species not in (a, b):
            continue
        donor = b if a == species else a
        if donor not in donors:
            continue
        blocks = json.loads((root / 'synteny' / job['id'] / 'blocks.json').read_text())
        targets_by_query, queries_by_target, interior = defaultdict(set), defaultdict(set), set()
        for block in blocks:
            for index, pair in enumerate(block):
                target, query = pair if a == species else reversed(pair)
                targets_by_query[query].add(target)
                queries_by_target[target].add(query)
                if 0 < index < len(block) - 1:
                    interior.add((target, query))
        donor_lengths = {query: len(sequence) for query, sequence in proteins[donor].items()}
        anchored = {(target, query) for target, query in interior
                    if len(targets_by_query[query]) == len(queries_by_target[target]) == 1}
        left, right = (target_lengths, donor_lengths) if a == species else (donor_lengths, target_lengths)
        # Keep the ordinary 75% donor floor. Also rank terminal deficits down
        # to the terminal screen's 65% floor in the same reciprocal pass.
        coverage = (.90, .65) if a == species else (.65, .90)
        terminal = []
        matches = reciprocal_matches(root / 'synteny' / job['id'] / 'target.query.last', left, right,
                                     min_identity=params['minimum_identity'],
                                     coverage_a=coverage[0], coverage_b=coverage[1],
                                     terminal_hits=terminal, target_is_a=a == species, anchors=queries_by_target)
        reciprocal, strong = set(), {}
        for x, y, metrics in matches:
            pair = (x, y) if a == species else (y, x)
            covered = min(metrics['coverage_a'], metrics['coverage_b'])
            if covered >= .75:
                reciprocal.add(pair)
            if metrics['identity'] >= .50:
                strong[pair] = covered
        for owners, source, query, ambiguous in rescue_architecture.complementary_targets(
                root / 'synteny' / job['id'] / 'target.query.last', a == species, target_lengths, donor_lengths,
                root / 'prepared' / species / 'genes.bed', root / 'prepared' / donor / 'genes.bed',
                locus_ids, donor, params, counts):
            architecture[owners][source, query] = ambiguous
        for target, query, side in terminal:
            locus = locus_ids.get(target)
            if locus:
                terminals[locus, side].append((donor, query, query in queries_by_target.get(target, ()),
                                               (target, query) in strong))
                if side == 'internal':
                    strong.pop((target, query), None)
        for target, query in sorted(anchored | reciprocal):
            locus = locus_ids.get(target)
            target_length = target_lengths.get(target, 0)
            donor_length = donor_lengths.get(query, 0)
            if not locus or not target_length or donor_length - target_length < max(15, .10 * target_length):
                continue
            if (target, query) in anchored:
                basis = 'syntenic_locus'
            elif targets_by_query.get(query, {target}) == {target} and queries_by_target.get(target, {query}) == {query}:
                basis = 'reciprocal_locus'
            else:
                if strong.get((target, query), 0) >= .90:
                    unplaced[locus].append((donor, query))
                continue
            candidates[locus].append({'species': species, 'gene_id': locus, 'donor': donor,
                                      'query': query, basis: locus})
    for (locus, side), rows in terminals.items():
        sequence_only = not any(anchored for _, _, anchored, _ in rows)
        if sequence_only:
            if side == 'internal':
                continue
            rows = [row for row in rows if row[3]]
        if len({row[0] for row in rows}) < 2:
            continue
        nominated = {(r['donor'], r['query']) for r in candidates[locus]}
        for donor, query, _, _ in rows:
            if (donor, query) not in nominated:
                candidates[locus].append({'species': species, 'gene_id': locus, 'donor': donor, 'query': query,
                                          **({'sequence_extension': True} if sequence_only else {}),
                                          **({'internal_gap_locus': locus} if side == 'internal' else
                                             {'terminal_locus': locus, 'terminal_side': side})})
    # A different block assignment alone cannot veto a full reciprocal match.
    # Preserve existing terminal nominations and their side-specific checks.
    for locus, pairs in unplaced.items():
        nominated = {(r['donor'], r['query']) for r in candidates[locus]}
        for donor, query in pairs:
            if (donor, query) not in nominated:
                candidates[locus].append({'species': species, 'gene_id': locus, 'donor': donor, 'query': query,
                                          'reciprocal_locus': locus, 'sequence_extension': True})
    targets = [row for locus in sorted(candidates) if len({r['donor'] for r in candidates[locus]}) >= 2
               for row in candidates[locus]]
    return rescue_architecture.add_targets(targets, species, architecture, counts)


def reuse_repair_search(cached, directory, queries):
    """Reuse only identical local windows from the verified prediction producer."""
    if not cached or not cached.local_search_compatible:
        return False
    cached.check()
    receipt = json.loads((cached.directory / 'receipt.json').read_text())
    old = cached.directory / 'model_repair_search'
    members = ('targets.json', LOCAL_RECORDS, INTERVAL_ARCHIVE)
    hashes = {str(old / leaf): receipt['files'].get('model_repair_search/' + leaf) for leaf in members}
    if not all(hashes.values()):
        return False
    if any(not Path(path).resolve(strict=True).is_relative_to(cached.directory.resolve()) for path in hashes):
        raise ValueError('Model repair search escapes prediction producer')
    cached.batch.read(hashes, expected=hashes)
    fields = ('id', 'species', 'gene_id', 'donor', 'query', 'seqid', 'start', 'end')
    def identity(rows):
        return [tuple(row[k] for k in fields) for row in rows]
    if identity(json.loads((old / 'targets.json').read_text())) != identity(queries.values()):
        return False
    # Keep the compact archive for subsequent admission replay. The current
    # nomination metadata and genomic validation are both recomputed.
    for leaf in members[1:]:
        shutil.copyfile(old / leaf, directory / leaf)
        require_same_key(hashes[str(old / leaf)], digest(directory / leaf))
    cached.check()
    return True


def search_model_repair_targets(tmp, targets, existing, ownership, proteins, genome, code, params, cpus, *,
                                archive_name='model_repair_search', cached=None, counts=None):
    """Project selected donor proteins near specified existing loci for review."""
    if not targets:
        return []
    target_ids = {gene for row in targets for gene in row.get('architecture_owners', [row['gene_id']])}
    owners = {row['gene_id']: row for row in existing if row['gene_id'] in target_ids}
    windows, queries = defaultdict(list), {}
    for index, target in enumerate(targets):
        owner = owners.get(target['gene_id'])
        members = [owners.get(key) for key in target.get('architecture_owners', [target['gene_id']])]
        if target.get('architecture_owners') and (not all(members) or any(
                not m.get('cds') or m['strand'] not in {'+', '-'} or m['seqid'] != owner['seqid']
                or m['strand'] != owner['strand'] for m in members)):
            continue
        if not owner or not owner.get('cds') or owner['strand'] not in {'+', '-'}:
            if any(target.get(k) for k in ('syntenic_locus', 'reciprocal_locus', 'internal_gap_locus', 'terminal_locus')):
                continue
            raise ValueError('Unknown or invalid coding owner for model repair: ' + target['gene_id'])
        if target['query'] not in proteins[target['donor']]:
            raise ValueError('Unknown prepared model repair donor protein: ' + target['query'])
        padding = max(2000, params['padding'])
        start = max(0, min(m['start'] for m in members) - padding)
        end = min(genome.get_reference_length(owner['seqid']), max(m['end'] for m in members) + padding)
        if end - start > params['max_interval']:
            if target.get('architecture_owners') or any(target.get(k) for k in ('syntenic_locus', 'reciprocal_locus', 'internal_gap_locus', 'terminal_locus')):
                continue
            raise ValueError('Model repair target exceeds max interval: ' + target['gene_id'])
        identifier = f'review_{index + 1}'
        query = {**target, 'id': identifier, 'seqid': owner['seqid'], 'start': start, 'end': end}
        windows[owner['seqid'], start, end].append(query)
        queries[identifier] = query
    if not windows:
        return []
    directory = tmp / archive_name
    directory.mkdir(parents=True)
    atomic_json(directory / 'targets.json', list(queries.values()))
    if reuse_repair_search(cached, directory, queries):
        if counts is not None:
            counts['reused_local_queries'] += len(queries)
        return replay_model_repair_search(directory, targets, ownership, proteins, genome, code, params, counts=counts)
    predictions = search_intervals(directory, windows, proteins, genome, code, params['max_intron'], cpus,
                                   compact=True, deduplicate_queries=True)
    return validate_model_repair_predictions(predictions, queries, ownership, genome, code, params, counts=counts)


def validate_model_repair_predictions(predictions, queries, ownership, genome, code, params, *, counts=None):
    counts = defaultdict(int) if counts is None else counts
    checked = []
    for model in predictions:
        target = queries[model['query']]
        offset = target['start']
        genomic = {**model, 'seqid': target['seqid'],
                   'cds': [[a + offset, b + offset, p] for a, b, p in model['cds']]}
        candidate = validate_model(genomic, genome, code, params)
        if (candidate['problems'] or any(a < target['start'] or b > target['end']
                                         for a, b, _ in candidate['cds'])):
            for reason in candidate['problems'] or ['outside_projection_window']:
                counts[reason] += 1
            continue
        if target.get('sequence_extension') and (candidate['identity'] < .50 or candidate['coverage'] < .90):
            counts['weak_terminal_projection'] += 1
            continue
        candidate['start'] = min(b[0] for b in candidate['cds'])
        candidate['end'] = max(b[1] for b in candidate['cds'])
        existing = ownership.overlapping(candidate)
        identifiers = sorted(row['gene_id'] for row in existing)
        if (target['gene_id'] not in identifiers or any(row['strand'] != candidate['strand'] for row in existing)
                or (target.get('sequence_extension') and len(identifiers) != 1)
                or (target.get('architecture_owners') and sorted(target['architecture_owners']) != identifiers)):
            counts['projection_ownership_mismatch'] += 1
            continue
        candidate.update(evidence=target, search='model_repair', revision_owner_ids=identifiers,
                         problems=['overlap_existing_annotation'])
        checked.append(candidate)
    return checked


def replay_model_repair_search(directory, targets, ownership, proteins, genome, code, params, *, counts=None):
    """Revalidate the old local alignments without invoking a predictor."""
    paths = (directory / 'targets.json', directory / LOCAL_RECORDS, directory / INTERVAL_ARCHIVE)
    old_targets, records_path, archive_path = paths
    if not any(path.is_file() for path in paths):
        return []
    if not all(path.is_file() for path in paths):
        raise ValueError('Incomplete archived model repair search')
    identity = rescue_architecture.target_identity
    # A current automatic nomination can use the same frozen alignment even
    # when the original query was also requested by an explicit target table.
    current = {identity(row): row for row in targets}
    old = {row['id']: row for row in json.loads(old_targets.read_text())}
    queries = {key: {**row, **current[identity(row)]} for key, row in old.items() if identity(row) in current}
    for key, row in queries.items():
        for flag in ('syntenic_locus', 'reciprocal_locus', 'internal_gap_locus', 'terminal_locus', 'terminal_side',
                     'architecture_owners', 'ambiguous_projection', 'sequence_extension'):
            if flag not in current[identity(old[key])]:
                row.pop(flag, None)
    if not queries:
        return []

    def predictions(archive):
        seen = set()
        for record in local_search_records(records_path):
            seqid, start, end = (record[k] for k in ('seqid', 'start', 'end'))
            ids = set()
            for evidence in record['queries']:
                key = evidence['candidate']
                if key not in queries:
                    continue
                query = queries[key]
                if (key in seen or (query['seqid'], query['start'], query['end']) != (seqid, start, end)
                        or (query['donor'], query['query']) != (evidence['donor'], evidence['query'])):
                    raise ValueError('Archived model repair query identity changed: ' + key)
                protein = proteins[query['donor']][query['query']]
                if hashlib.sha256(protein.encode()).hexdigest() != evidence['protein_sha256']:
                    raise ValueError('Archived model repair donor protein changed: ' + key)
                ids.add(key)
                seen.add(key)
            if ids:
                sequence = genome.fetch(seqid, start, end)
                if hashlib.sha256(sequence.encode()).hexdigest() != record['region_sha256']:
                    raise ValueError('Archived model repair genomic window changed')
                with archive.open(f"intervals/{record['index']}/models.gff") as stream:
                    yield from (row for row in iter_miniprot(io.TextIOWrapper(stream)) if row['query'] in ids)
        if seen != queries.keys():
            raise ValueError('Archived model repair queries lack frozen search inputs')

    with zipfile.ZipFile(archive_path) as archive:
        return validate_model_repair_predictions(predictions(archive), queries, ownership, genome, code, params, counts=counts)


def model_repair_geometry(model, ownership):
    """Bind a substantially overlapping coding path to exactly one source locus."""
    owners = ownership.overlapping(model)
    if len(owners) != 1 or owners[0]['strand'] != model['strand'] or not owners[0].get('cds'):
        return [], False
    owner = owners[0]
    result = _repair_overlap(model, owner['gene_id'], owner['cds'])
    if result[0]:
        return result
    # A long alternative exon can dilute coverage of the gene-wide union.
    # Preserve the one-owner constraint and test each actual transcript CDS.
    matches = [_repair_overlap(model, owner['gene_id'], blocks)
               for blocks in owner.get('transcript_cds', {}).values()]
    return max((v for v in matches if v[0]), key=lambda v: (
        v[1], v[0][0]['overlap_bases'], -v[0][0]['cds_bases']), default=([], False))


def _repair_overlap(model, gene_id, blocks):
    old_blocks = {tuple(block) for block in blocks}
    union = []
    for start, end in sorted(old_blocks):
        if union and start <= union[-1][1]:
            union[-1][1] = max(end, union[-1][1])
        else:
            union.append([start, end])
    old_length = sum(b - a for a, b in union)
    new_length = sum(b - a for a, b, _ in model['cds'])
    shared = sum(max(0, min(b, y) - max(a, x))
                 for a, b in union for x, y, _ in model['cds'])
    if 3 * shared < 2 * old_length or 4 * shared < 3 * new_length:
        return [], False
    geometry = [{'gene_id': gene_id, 'cds_bases': old_length, 'overlap_bases': shared}]
    return geometry, old_blocks == {tuple(block[:2]) for block in model['cds']}


def model_repair_candidates(models, ownership, species, source_gff):
    """Publish complete one-locus repairs without changing rescue admission."""
    candidates, paths = {}, {}
    placement = {'overlap_existing_annotation', 'unanchored_genome_search',
                 'outside_expected_synteny_interval'}
    for model in models:
        evidence = model.get('evidence', {})
        if (len(model.get('revision_owner_ids', [])) != 1 or not model.get('sequence')
                or evidence.get('ambiguous_projection') or set(model['problems']) - placement
                or not evidence.get('donor') or not evidence.get('query')
                or any(evidence.get(flag) for flag in ('annevo', 'oriongeno', 'boundary_candidate',
                                                       'retained_annotation_candidate'))):
            continue
        shape = coding_shape(model)
        if shape not in paths:
            paths[shape] = model_repair_geometry(model, ownership)
        geometry, exact = paths[shape]
        if not geometry:
            continue
        key = shape, geometry[0]['gene_id']
        identifier = species + '_ggrepair_' + hashlib.sha256(repr(key).encode()).hexdigest()[:16]
        sequence_hash = hashlib.sha256(model['sequence'].encode()).hexdigest()
        row = candidates.setdefault(identifier, {
            'candidate_id': identifier, 'seqid': model['seqid'], 'strand': model['strand'],
            'cds': model['cds'], 'owner_overlap': geometry, 'cds_sha256': sequence_hash,
            'kind': 'phase_only' if exact else 'coding_path', 'support': [],
        })
        if row['cds_sha256'] != sequence_hash:
            raise ValueError('Inconsistent CDS for reviewed model repair: ' + identifier)
        support = {'donor': evidence['donor'], 'query': evidence['query'],
                   'coverage': model['coverage'], 'identity': model['identity'], 'flags': sorted(model['problems'])}
        for basis in ('syntenic_locus', 'reciprocal_locus', 'internal_gap_locus', 'terminal_locus'):
            if evidence.get(basis) == geometry[0]['gene_id']:
                support[basis] = evidence[basis]
                if basis == 'terminal_locus':
                    support['terminal_side'] = evidence['terminal_side']
        if support not in row['support']:
            row['support'].append(support)

    # Read declared phases only for exact-coordinate paths. Ordinary exact
    # homology hits and valid complementary-phase annotations are unchanged.
    def block_keys(row):
        return [(row['seqid'], row['strand'], a, b) for a, b, _ in row['cds']]
    phases = {key: set() for row in candidates.values() if row['kind'] == 'phase_only' for key in block_keys(row)}
    if phases:
        with open_text(Path(source_gff)) as handle:
            for line in handle:
                if line.strip() == '##FASTA':
                    break
                if line.startswith('#') or not line.strip():
                    continue
                fields = line.rstrip().split('\t')
                if len(fields) == 9 and fields[2] == 'CDS':
                    key = fields[0], fields[6], int(fields[3]) - 1, int(fields[4])
                    if key in phases:
                        phases[key].add(fields[7])
    published = []
    for identifier, row in sorted(candidates.items()):
        if row['kind'] == 'phase_only':
            declared = [phases[key] for key in block_keys(row)]
            if any(len(values) != 1 or not values <= {'0', '1', '2'} for values in declared):
                continue
            source_blocks = [{'start': a, 'end': b, 'phase': next(iter(values))}
                             for (a, b, _), values in zip(row['cds'], declared, strict=True)]
            if phase_conventions(source_blocks):
                continue
        row['support'].sort(key=lambda hit: (hit['donor'], hit['query'], -hit['coverage'], -hit['identity'], hit['flags']))
        published.append(row)
    return published


def consolidate(validated, existing, species, nearest=(), *, retained_paths=None, ownership=None,
                params=None, short_audit=None):
    if ownership is None:
        ownership = OwnershipIndex(existing)
    unique = {}
    placement_problems = {'unanchored_genome_search', 'outside_expected_synteny_interval'}
    retained_paths = retained_paths or {}
    previous_axis, previous_blocks = None, None
    for model in validated:
        # Consecutive donor alignments often share the same target CDS. Its
        # geometry and ownership are independent of donor evidence and status.
        axis = model["seqid"], model["strand"]
        blocks = model["cds"]
        if axis != previous_axis or blocks != previous_blocks:
            shape = coding_shape(model)
            start = min((e[0] for e in blocks), default=0)
            end = max((e[1] for e in blocks), default=0)
            model["start"], model["end"] = start, end
            owners = ownership.overlapping(model)
            identifiers = tuple(sorted({o["gene_id"] for o in owners if o.get("gene_id")})) if owners else None
            previous_axis, previous_blocks = axis, blocks
        else:
            model["start"], model["end"] = start, end
        # Length is admission policy, independent of the reusable raw validation.
        # Gate before ranking so a withheld path cannot suppress a longer one.
        if (species and model.get("sequence") and not set(model["problems"]) - placement_problems
                and not short_cds.allows(params or {}, species, model.get("search") or "rescue", model, short_audit)):
            model["problems"] = [*model["problems"], short_cds.PROBLEM]
        # Historical status cannot replace current QC. Only source-bound,
        # unchanged complete CDS can retain their existing annotation position.
        model.pop('retained_coding_path', None)
        previous = retained_paths.get(shape)
        if (previous and not set(model['problems']) - placement_problems and model.get('sequence')
                and hashlib.sha256(model['sequence'].encode()).hexdigest() == previous['sequence_sha256']):
            model['problems'] = sorted(set(model['problems']) - placement_problems)
            model['retained_coding_path'] = copy.deepcopy(previous)
            model['placement_evidence'] = {'classification': 'retained_annotation',
                'basis': 'source_bound_previously_adopted_cds', 'orthology': 'unassigned', 'expected_copy': 'unassigned',
                'current_assessment': model.get('placement_evidence')}
        if identifiers is not None:
            model["problems"] = sorted(set(model["problems"]) | {"overlap_existing_annotation"})
            model["revision_owner_ids"] = list(identifiers)
            model["revision_disposition"] = "existing_model_refinement" if len(identifiers) == 1 else "ambiguous_split_or_merge"
        model["status"] = "unresolved" if model["problems"] else "accepted"
        if model["status"] == "accepted":
            model["model_id"] = species + "_ggrescue_" + hashlib.sha256(repr(shape).encode()).hexdigest()[:16]
            evidence = {**model.get("evidence", {}), "alignment": {
                "coverage": model.get("coverage", 0), "identity": model.get("identity", 0),
                "problems": list(model["problems"])}}
            if shape in unique:
                unique[shape]["support"].append(evidence)
                model["status"] = "duplicate_support"
            else:
                model["support"] = [evidence]
                unique[shape] = model
    accepted = sorted(unique.values(), key=lambda m: (m["seqid"], m["start"], m["end"]))
    resolve_coding_paths(accepted, nearest)
    for model in validated:
        if model["status"] != "duplicate_support":
            continue
        primary = unique[coding_shape(model)]
        if primary["status"] == "unresolved":
            model["status"] = "unresolved"
            model["problems"] = sorted(set(model["problems"]) | set(primary["problems"]))
    return validated


def refine_gemoma(tmp, root, plan, source, regions, genome, validated, cpus):
    jar = plan["request"]["gemoma_jar"]
    if digest(jar) != plan["request"]["files"][jar]:
        raise ValueError("GeMoMa jar changed")
    java = plan["request"]["gemoma_java"]
    if digest(java) != plan["request"]["files"][java]:
        raise ValueError("GeMoMa Java executable changed")
    params = parameters_for(plan["request"], source.get("species", ""))
    for donor in sorted({r["donor"] for r in regions}):
        ref = plan["request"]["sources"][donor]
        verify_sources(plan, [donor], ["genome", "gff"])
        mapping = {r["jcvi_id"]: r for r in table(root / "prepared" / donor / "genes.id_map.tsv") if r["status"] == "selected"}
        admission = {r["original_id"]: r for r in json.loads(
            (root / "prepared" / donor / "genes.anchor_admission.json").read_text())["records"]}
        transcripts = {}
        with open_text(Path(ref["gff"])) as handle:
            for line in handle:
                if line.startswith("##FASTA"):
                    break
                if line.startswith("#") or not line.strip():
                    continue
                fields = line.rstrip().split("\t")
                if len(fields) == 9 and fields[2] in {"mRNA", "transcript"}:
                    attr = attributes(fields[8])
                    if "ID" in attr:
                        transcripts[attr["ID"]] = attr.get("Parent", "").split(",")
        subset = [r for r in regions if r["donor"] == donor]
        directory = tmp / ("gemoma_" + donor)
        directory.mkdir()
        proteins = None
        # Separate queries avoid merging duplicate transcript IDs across WGD
        # intervals in GeMoMa's selected-file lookup.
        for r in subset:
            row = mapping[r["query"]]
            evidence = admission.get(row["original_id"], {}).get("selected_evidence", [])
            if any(e.get("phase_convention") == "complementary" for e in evidence):
                (directory / (r["id"] + ".skipped.json")).write_text(json.dumps(
                    {"reason": "unsupported_reference_phase_convention", "evidence": evidence}) + "\n")
                continue
            aliases = {row["original_id"], row["original_id"].removeprefix(donor + "_")}
            matches = sorted(set(transcripts) & aliases)
            if not matches:
                matches = sorted(t for t, parents in transcripts.items() if row["locus_id"] in parents)
            if len(matches) != 1 or r["expected_strand"] not in {"+", "-"}:
                (directory / (r["id"] + ".skipped.json")).write_text(json.dumps({"reason": "ambiguous_reference_transcript_or_strand", "transcripts": matches}) + "\n")
                continue
            selected = directory / (r["id"] + ".tsv")
            selected.write_text(f"{matches[0]}\t{r['seqid']}\t{r['expected_strand']}\t{r['start'] + 1}\t{r['end']}\n")
            out = directory / r["id"]
            run([java, "-jar", jar, "CLI", "GeMoMaPipeline", "s=own", f"i={donor}",
                 f"a={ref['gff']}", f"g={ref['genome']}", f"t={tmp / 'genome.fa'}", f"selected={selected}",
                 "tblastn=true", "AnnotationFinalizer.r=NO", "GeMoMa.Score=ReAlign",
                 f"threads={cpus}", f"outdir={out}"], directory, r["id"])
            result = out / "final_annotation.gff"
            if not result.exists():
                raise RuntimeError("GeMoMa did not write final_annotation.gff")
            groups = {}
            for line in result.read_text().splitlines():
                if line.startswith("#") or not line.strip():
                    continue
                f = line.split("\t")
                if len(f) != 9:
                    raise ValueError("Invalid GeMoMa GFF row")
                attr = attributes(f[8])
                if f[2] in {"mRNA", "transcript"}:
                    groups[attr["ID"]] = {"query": r["id"], "seqid": f[0], "strand": f[6], "cds": [],
                                         "frameshift": False, "coverage": 0.0, "identity": 0.0,
                                         "evidence": r, "search": "gemoma", "id": attr["ID"]}
                elif f[2] == "CDS":
                    for parent in attr["Parent"].split(","):
                        if parent not in groups or (f[0], f[6]) != (groups[parent]["seqid"], groups[parent]["strand"]):
                            raise ValueError("Unbound or inconsistent GeMoMa CDS")
                        groups[parent]["cds"].append([int(f[3]) - 1, int(f[4]), int(f[7])])
            # Re-align each refined CDS to its donor protein for comparable QC.
            for model in groups.values():
                checked = validate_model(model, genome, source["genetic_code"],
                                         {**params, "minimum_coverage": 0, "minimum_identity": 0,
                                          "minimum_broad_coverage": 0})
                protein = str(Seq(checked["sequence"][:len(checked["sequence"]) // 3 * 3]).translate(table=source["genetic_code"])).rstrip("*")
                if proteins is None:
                    proteins = {i: s for i, _, s in fasta_records(root / "prepared" / donor / "genes.pep")}
                reference = proteins[r["query"]]
                over_budget = len(reference) * len(protein) > params.get("terminal_max_alignment_cells", 25_000_000)
                alignment = None
                if protein and not over_budget:
                    from Bio.Align import PairwiseAligner
                    aligner = PairwiseAligner(mode="global", match_score=2, mismatch_score=-1,
                                              open_gap_score=-5, extend_gap_score=-1)
                    alignment = aligner.align(reference, protein)[0]
                aligned = sum(b - a for a, b in alignment.aligned[0]) if alignment else 0
                matches = sum(reference[a + k] == protein[c + k] for (a, b), (c, d) in zip(*alignment.aligned, strict=True)
                              for k in range(b - a)) if alignment else 0
                checked["coverage"] = aligned / len(reference)
                checked["identity"] = matches / aligned if aligned else 0
                if aligned:
                    checked.update(query_start=int(alignment.aligned[0][0][0]),
                                   query_end=int(alignment.aligned[0][-1][1]), query_length=len(reference))
                    checked["query_span_coverage"] = (checked["query_end"] - checked["query_start"]) / len(reference)
                checked["problems"].extend(homology_problems(checked["coverage"], checked["identity"], params))
                if over_budget:
                    checked["problems"].append("donor_alignment_budget_exceeded")
                raw_prediction = {key: checked[key] for key in RAW_FIELDS if key in checked}
                raw_prediction["cds"] = [list(block) for block in model["cds"]]
                raw_prediction["evidence"] = dict(model["evidence"])
                checked = complete_terminals(checked, genome, source["genetic_code"], params, reference, validate_model)
                checked = revalidate_boundaries(checked, genome, source["genetic_code"], params, reference, validate_model)
                checked["raw_prediction"] = raw_prediction
                validated.append(check_interval(checked))


def admitted_rescue_models(models, species, params, nearest, audit):
    """Recheck frozen primary and alternative paths before deriving a new bundle."""
    for model in models:
        paths = [model, *model.get("alternative_coding_paths", ())]
        kept = [p for p in paths if short_cds.allows(params, species, "frozen_rescue", p, audit)]
        if len(kept) == len(paths):
            yield model
            continue
        # The old path ranking and donor counts no longer describe this group.
        for path in kept:
            for key in ("alternative_coding_paths", "path_selection", "locus_support", "parent_model_id"):
                path.pop(key, None)
            path.update(status="accepted", start=min(a for a, _, _ in path["cds"]),
                        end=max(b for _, b, _ in path["cds"]))
        resolve_coding_paths(kept, nearest)
        yield from (p for p in kept if p["status"] == "accepted")


def rescue_selection_attributes(model, path=None):
    """Export locus corroboration without assigning it to every coding path."""
    selection = model.get("path_selection")
    if not selection:
        return ""
    locus = model["locus_support"]
    values = [("representative_status", selection["representative_status"]),
              ("representative_selection_policy", selection["selection_policy"]),
              ("locus_independent_donor_species_count", len(locus["independent_donor_species"])),
              ("rescue_orthology", locus["orthology"]), ("rescue_expected_copy", locus["expected_copy"])]
    if path is not None:
        targets = {row["target"] for item in [model, *model.get("alternative_coding_paths", [])]
                   for row in [item.get("evidence", {}), *item.get("support", [])] if row.get("target")}
        donors = {donor for donor, _, _ in alignment_support(path)} - targets
        values.append(("path_independent_donor_species_count", len(donors)))
    return ";" + ";".join(f"{key}={quote(str(value), safe='')}" for key, value in values)


def finalize(root, plan, names=None, destination=Path("augmented"), hash_workers=1, *, dependencies=None):
    names = names or plan["species"]
    source_proof = RescueSourceBatch(plan)
    plan_hash = plan_digest(root, plan, verification=source_proof)
    key = {"plan": plan_hash, "rescue_receipts": {
        n: digest(root / "rescued" / n / "receipt.json") for n in names}}
    def guard():
        require_same_key(plan_hash, plan_digest(root, plan, verification=source_proof))
        for name in names:
            expected = rescue_key(root, plan, name, dependency_snapshot=dependency_snapshot, plan_hash=plan_hash)
            if not verified_dependency(dependency_snapshot, root / "rescued" / name, expected):
                raise ValueError("Rescue incomplete or corrupted: " + name)
        verify_sources(plan, names, ["fasta", "gff", "genome", "busco"], verification=source_proof)
        require_same_key(key["rescue_receipts"], {
            n: digest(root / "rescued" / n / "receipt.json") for n in names})
    def build(tmp):
        for subdir in ("species_cds", "species_gff", "anchor_admission"):
            (tmp / subdir).mkdir()
        rows = []
        import short_cds_gff
        short_audit = []
        admission_summaries = {}
        alternative_counts = {}
        for name in names:
            source = plan["request"]["sources"][name]
            params = plan["request"].get("parameters", {})
            worker = root / "rescued" / name
            models = list(admitted_rescue_models(iter_accepted_models(worker, verification=source_proof),
                          name, params, plan.get("nearest_references", {}).get(name, ()),
                          None if (worker / short_cds.AUDIT).is_file() else short_audit))
            if screen := plan["request"].get("rrna"):
                folder = tmp / "rrna" / name
                folder.mkdir(parents=True)
                rescue_rrna.final_check(screen, models, folder, cpus=hash_workers)
                for kind in ("input", "corrected", "anchors"):
                    for suffix in ("json", "tsv"):
                        filename = f"rrna_{kind}.{suffix}"
                        shutil.copyfile(root / "prepared" / name / filename, folder / filename)
            alternative_counts[name] = sum(len(m.get("alternative_coding_paths", [])) for m in models)
            cds = final_path(tmp / "species_cds" / (name + ".rescue.cds.fa"))
            gff = final_path(tmp / "species_gff" / (name + ".rescue.gff3"))
            mapping = json.loads((root / "prepared" / name / "mapping.json").read_text())
            withheld = short_cds_gff.evaluate(source["gff"], source["genome"], name, source["genetic_code"],
                                               params, short_audit, mapping=mapping)
            excluded = {(alias, dna) for aliases, dna in withheld.values() for alias in aliases}
            existing_ids = set()
            with text_writer(cds) as out:
                for identifier, header, sequence in fasta_records(Path(source["fasta"])):
                    if excluded and any((key, sequence.upper()) in excluded
                                        for key in (identifier, identifier.removeprefix(name + "_"))):
                        continue
                    if identifier in existing_ids:
                        raise ValueError("Duplicate original CDS ID")
                    existing_ids.add(identifier)
                    out.write(f">{header}\n{sequence}\n")
                for model in models:
                    if model["model_id"] in existing_ids:
                        raise ValueError("Rescued ID collides with original")
                    out.write(f">{model['model_id']}\n{model['sequence']}\n")
            with contextlib.closing(short_cds_gff.filtered_lines(source["gff"], withheld)) as original, text_writer(gff) as out:
                gff_ids = set()
                embedded_directive, last_line = "", ""
                for line in original:
                    if line.strip() == "##FASTA":
                        embedded_directive = line
                        break
                    out.write(line)
                    last_line = line
                    if not line.startswith("#"):
                        fields = line.rstrip().split("\t")
                        if len(fields) == 9 and "ID" in (parsed := attributes(fields[8])):
                            gff_ids.add(parsed["ID"])
                if last_line and not last_line.endswith("\n"):
                    out.write("\n")
                for model in models:
                    identifier = model["model_id"]
                    common = [model["seqid"], "genegalleon_rescue", "", str(model["start"] + 1),
                              str(model["end"]), ".", model["strand"], ".", ""]
                    feature, attribute = mapping["feature"], mapping["attribute"]
                    gene_level = feature == "gene" or (feature in {"mRNA", "transcript"} and attribute == "Parent")
                    gene = identifier if gene_level else identifier + ".gene"
                    transcript = identifier + ".t1" if gene_level or (feature == "CDS" and attribute == "ID") else identifier
                    cds_ids = [identifier if feature == "CDS" and attribute == "ID" else f"{identifier}.cds{i}"
                               for i in range(1, len(model["cds"]) + 1)]
                    new_ids = {gene, transcript, *cds_ids}
                    if new_ids & gff_ids:
                        raise ValueError("Rescued GFF ID collides with original or another new model")
                    gff_ids.update(new_ids)
                    def fields(kind, attr, feature=feature, attribute=attribute, identifier=identifier):
                        if kind == feature and attribute not in {"ID", "Parent"}:
                            attr += f";{attribute}={identifier}"
                        return attr
                    alternative_paths = model.get("alternative_coding_paths", [])
                    gene_start = min([model["start"], *[min(b[0] for b in a["cds"]) for a in alternative_paths]])
                    gene_end = max([model["end"], *[max(b[1] for b in a["cds"]) for a in alternative_paths]])
                    locus_attributes = rescue_selection_attributes(model)
                    if any(plan['request'].get(e) for e in ('annevo', 'oriongeno')):
                        import annevo_gene_models
                        locus_attributes += annevo_gene_models.gff_attributes(model.get('support', [model.get('evidence', {})]))
                    if model.get('search') == 'oriongeno_without_donor':
                        locus_attributes += ';rescue_admission=oriongeno_without_donor;locus_independent_donor_species_count=0'
                    out.write("\t".join([*common[:2], "gene", str(gene_start + 1), str(gene_end), *common[5:8], fields("gene", "ID=" + gene + locus_attributes)]) + "\n")
                    transcript_feature = "transcript" if feature == "transcript" else "mRNA"
                    out.write("\t".join([*common[:2], transcript_feature, *common[3:8], fields(transcript_feature, f"ID={transcript};Parent={gene}" + rescue_selection_attributes(model, model))]) + "\n")
                    for cds_id, (start, end, phase) in zip(cds_ids, model["cds"], strict=True):
                        out.write("\t".join([model["seqid"], "genegalleon_rescue", "CDS", str(start + 1), str(end), ".",
                                            model["strand"], str(phase), fields("CDS", f"ID={cds_id};Parent={transcript}")]) + "\n")
                    for alternative in alternative_paths:
                        alt_id = identifier + ".alt_" + alternative["model_id"].rsplit("_", 1)[-1]
                        start, end = min(b[0] for b in alternative["cds"]), max(b[1] for b in alternative["cds"])
                        ids = {alt_id, *[f"{alt_id}.cds{i}" for i in range(1, len(alternative["cds"]) + 1)]}
                        if ids & gff_ids:
                            raise ValueError("Alternative coding path GFF ID collides")
                        gff_ids.update(ids)
                        out.write("\t".join([model["seqid"], "genegalleon_rescue", transcript_feature, str(start + 1), str(end),
                                            ".", model["strand"], ".", f"ID={alt_id};Parent={gene};support=homology_coding_path" + rescue_selection_attributes(model, alternative)]) + "\n")
                        for i, (s, e, phase) in enumerate(alternative["cds"], 1):
                            out.write("\t".join([model["seqid"], "genegalleon_rescue", "CDS", str(s + 1), str(e), ".",
                                                model["strand"], str(phase), f"ID={alt_id}.cds{i};Parent={alt_id}"]) + "\n")
                if embedded_directive:
                    out.write(embedded_directive)
                    out.writelines(original)
            # Exercise the same full-ID annotation mapping used by downstream synteny.
            check = tmp / ("check_" + name)
            check.mkdir()
            _, checked_mapping = prepare_rescue_genome(
                {**source, "fasta": str(cds), "gff": str(gff), "feature": mapping["feature"],
                 "attribute": mapping["attribute"]}, check, "check", 1.0,
                required_ids=[m["model_id"] for m in models])
            admission_summaries[name] = checked_mapping["anchor_admission"]
            for suffix in ("json", "tsv"):
                shutil.copyfile(check / ("check.anchor_admission." + suffix),
                                tmp / "anchor_admission" / (name + "." + suffix))
            shutil.rmtree(check)
            rows.append((name, len(existing_ids), len(models), len(existing_ids) + len(models),
                         source["quality"]["complete_pct"], str(root / destination / "species_cds" / cds.name),
                         str(root / destination / "species_gff" / gff.name), source["genome"]))
        short_cds.verify(plan["request"].get("parameters", {}))
        short_cds.write(tmp, short_audit, include=(root / "rescued" / name for name in names))
        write_tsv(tmp / "inputs.tsv", ("species", "original_cds", "rescued_models", "augmented_cds", "busco_before_pct",
                                        "cds", "gff", "genome"), rows)
        atomic_json(tmp / "summary.json", {"counting_unit": "new gene model", "species": len(rows),
                                           "rescued_models": sum(r[2] for r in rows), "changed_species": [r[0] for r in rows if r[2]],
                                           "common_references": plan["common_references"],
                                           "alternative_coding_paths": alternative_counts,
                                           "anchor_admission": admission_summaries,
                                           "gene_loss_calls": False, "plan_sha256": plan_hash})
    proof = (ReceiptSnapshot(lambda directory, key: verified(directory, key, hash_workers=hash_workers))
             if dependencies is None else contextlib.nullcontext(dependencies))
    with proof as dependency_snapshot:
        def publication_guard():
            dependency_snapshot.check_all()
            source_proof.check()
        result = stage(root, destination, key, build, guard, hash_workers=hash_workers,
                       publication_guard=publication_guard)
        source_proof.check()
        return result


def complete_worker(root, plan, name, cpus):
    """Bind fresh rescue, effective and BUSCO evidence to the worker receipt."""
    plan_sha = plan_digest(root, plan)
    worker_dir = root / "workers" / name
    rescued = root / "rescued" / name
    effective = root / "effective" / name
    summary = root / "qc/species_cds_busco_short" / (name + ".busco.short.txt")
    full = root / "qc/species_cds_busco_full" / (name + ".busco.full.tsv")
    qc_proof = FreshDigestBatch()
    with ReceiptSnapshot(lambda directory, key: verified(directory, key, hash_workers=cpus)) as dependencies:
        rescue_key_expected = rescue_key(root, plan, name, dependency_snapshot=dependencies)
        if not verified_dependency(dependencies, rescued, rescue_key_expected):
            raise ValueError("Rescue worker has no verified models")
        rescue_receipt = rescued / "receipt.json"
        rescue_sha = digest(rescue_receipt)
        effective_key = {"plan": plan_sha, "rescue_receipts": {name: rescue_sha}}
        if not verified_dependency(dependencies, effective, effective_key):
            raise ValueError("Rescue worker has no verified exported inputs")
        effective_receipt = effective / "receipt.json"
        files = {rescue_receipt: rescue_sha, effective_receipt: digest(effective_receipt)}
        for receipt, sha in tuple(files.items()):
            dependencies.check({receipt: sha})
            raw = receipt.read_bytes()
            require_same_key(sha, hashlib.sha256(raw).hexdigest())
            files.update({receipt.parent / member: checksum for member, checksum in json.loads(raw)["files"].items()})
        files.update({Path(path): sha for path, sha in qc_proof.read((summary, full)).items()})
        quality = busco_quality(summary)
        initial = plan["request"]["sources"][name]["quality"]
        if any(quality[k] != initial[k] for k in COMPARABLE_QUALITY):
            raise ValueError("Worker BUSCO is not comparable to the initial run")
        inputs = table(effective / "inputs.tsv")[0]
        if int(inputs["rescued_models"]) == 0 and quality != initial:
            raise ValueError("Unchanged species BUSCO differs from the initial run")
        receipt = {"key": {"plan": plan_sha, "species": name},
                   "files": {os.path.relpath(path, worker_dir): sha for path, sha in files.items()}}
        require_same_key(plan_sha, plan_digest(root, plan))
        try:
            dependencies.check_all()
            qc_proof.check()
        except (ReceiptChanged, OSError) as exc:
            raise ValueError("Worker dependencies changed during execution") from exc
        atomic_json(worker_dir / "receipt.json", receipt)


def qc_work_items(root, plan, indices, hash_workers=1):
    """Verify the exact effective inputs before dispatching or reusing BUSCO."""
    result = []
    for index in indices:
        name = plan["species"][index - 1]
        if not verified(root / "rescued" / name, rescue_key(root, plan, name), hash_workers=hash_workers):
            raise ValueError("Rescue incomplete or corrupted: " + name)
        effective_key = {"plan": plan_digest(root, plan), "rescue_receipts": {
            name: digest(root / "rescued" / name / "receipt.json")}}
        if not verified(root / "effective" / name, effective_key, hash_workers=hash_workers):
            raise ValueError("Effective inputs incomplete or corrupted: " + name)
        rows = table(root / "effective" / name / "inputs.tsv")
        if len(rows) != 1 or rows[0]["species"] != name:
            raise ValueError("Effective input table has the wrong species")
        done = verified(root / "workers" / name, {"plan": plan_digest(root, plan), "species": name}, hash_workers=hash_workers)
        result.append((index, name, rows[0]["cds"], rows[0]["rescued_models"], int(done)))
    return result


def export_destination(root, destination):
    """Keep review exports outside the frozen producer and its future stages."""
    destination = Path(destination).resolve()
    if destination.is_relative_to(Path(root).resolve()):
        raise ValueError("Review export destination must be outside the frozen rescue output")
    if destination.exists():
        raise FileExistsError("Review export destination already exists")
    return destination


def export_worker_diagnostics(root, plan, name, destination, cpus=1, *, candidates=()):
    """Publish detailed tables on demand from a verified raw or compact worker."""
    try:
        from rescue_model_store import iter_models
    except ImportError:
        from .rescue_model_store import iter_models
    destination = export_destination(root, destination)
    worker = root / "rescued" / name
    with ReceiptSnapshot(lambda path, key: verified(path, key, hash_workers=cpus)) as proof:
        if not verified_dependency(proof, worker, rescue_key(root, plan, name)):
            raise ValueError("Diagnostic export requires a complete verified rescue")
        files = json.loads((worker / "receipt.json").read_text())["files"]
        destination.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix=".working-diagnostics-", dir=destination.parent) as scratch:
            temp = Path(scratch) / "diagnostics"
            temp.mkdir()
            if rescue_diagnostics.SUMMARY in files:
                rescue_diagnostics.export_tables(worker, temp, iter_models(worker, verify=False), candidates)
            else:
                for stem in ("audit.tsv", "quality_flags.tsv"):
                    source = rescue_diagnostics.legacy_table(worker, stem)
                    if source is None or source.name not in files:
                        raise ValueError("Missing rescue details: " + stem)
                    if candidates:
                        with rescue_diagnostics.text_open(source, 'r') as stream:
                            rows = csv.reader(stream, delimiter='\t')
                            rescue_diagnostics.write_table(temp / stem, next(rows),
                                                           (row for row in rows if row[0] in candidates))
                    else:
                        opener = gzip.open if source.suffix == ".gz" else open
                        with opener(source, "rb") as stream, (temp / stem).open("xb") as target:
                            shutil.copyfileobj(stream, target)
            proof.check_all()
            if destination.exists():
                raise FileExistsError(destination)
            temp.rename(destination)
    return destination


def export_worker_inputs(root, plan, name, destination, *, combined=False, cpus=1):
    """Read a completed producer without rerunning it or changing its receipt."""
    try:
        from gene_model_catalog import indexed_genome
    except ImportError:
        from .gene_model_catalog import indexed_genome
    destination = export_destination(root, destination)
    directory = root / "rescued" / name
    key = rescue_key(root, plan, name)
    if not verified(directory, key, hash_workers=cpus):
        raise ValueError("Predictor input export requires a complete verified rescue")
    destination.parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(tempfile.mkdtemp(prefix=".working-search-inputs-", dir=destination.parent))
    tmp.rmdir()
    source = plan["request"]["sources"][name]
    donors = [name, *plan["donors"][name]]
    try:
        prepared_receipts = {}
        def verify_prepared():
            for donor in donors:
                folder = root / "prepared" / donor
                expected = {"plan": plan_digest(root, plan), "species": donor}
                if not verified(folder, expected, hash_workers=cpus):
                    raise ValueError("Predictor input export requires verified prepared donors")
                current = digest(folder / "receipt.json")
                if donor in prepared_receipts and prepared_receipts[donor] != current:
                    raise ValueError("Prepared donor changed during predictor input export")
                prepared_receipts[donor] = current
        verify_prepared()
        proteins = {donor: {i: s for i, _, s in fasta_records(root / "prepared" / donor / "genes.pep")} for donor in donors}
        verify_sources(plan, [name], ["genome", "fasta", "gff"])
        if (directory / LOCAL_RECORDS).exists() or (directory / "genome_search_inputs.jsonl.gz").exists():
            with indexed_genome(source["genome"]) as genome:
                result = export_inputs(directory, tmp, genome, proteins, combined=combined)
            if combined and (directory / "genome.unique.gff").is_file():
                expand_miniprot_queries(directory / "genome.unique.gff", tmp / "genome.gff", genome_aliases(directory))
                metadata = json.loads((directory / "search_inputs.json").read_text())
                if digest(tmp / "genome.gff") != metadata.get("expanded_genome_gff_sha256"):
                    raise ValueError("Regenerated genome GFF differs from frozen prediction stream")
        else:
            # Older publications retained the actual inputs. Copy only those
            # explicitly requested; never alter their original receipt members.
            tmp.mkdir()
            count = 0
            for interval in sorted((directory / "intervals").glob("*"), key=lambda p: int(p.name)):
                if not interval.is_dir():
                    continue
                paths = [interval / "region.fa", interval / "queries.fa"]
                if any(not path.is_file() for path in paths):
                    raise ValueError("Legacy predictor inputs lack reconstruction records")
                target = tmp / "intervals" / interval.name
                target.mkdir(parents=True)
                for path in paths:
                    shutil.copyfile(path, target / path.name)
                count += 1
            for filename in ["unresolved.unique.fa", *(["regions.fa", "queries.fa", "unresolved.fa", "genome.gff"] if combined else [])]:
                if (directory / filename).is_file():
                    shutil.copyfile(directory / filename, tmp / filename)
            result = {"local_windows": count, "combined_diagnostics": combined, "legacy_retained_inputs": True}
        verify_sources(plan, [name], ["genome", "fasta", "gff"])
        verify_prepared()
        if not verified(directory, key, hash_workers=cpus):
            raise ValueError("Rescue changed during predictor input export")
        atomic_json(tmp / "export_receipt.json", {
            "origin_receipt_sha256": digest(directory / "receipt.json"), "plan_sha256": plan_digest(root, plan),
            "prepared_receipts": prepared_receipts,
            "files": hash_outputs(tmp, workers=cpus, hash_function=digest), **result})
        tmp.rename(destination)
        return destination
    except BaseException:
        shutil.rmtree(tmp, ignore_errors=True)
        raise


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)
    additions = sub.add_parser('oriongeno-extend', help='Add donor-free OrionGeno loci to a completed rescue')
    additions.add_argument('--previous-output', type=Path, required=True)
    additions.add_argument('--output', type=Path, required=True)
    additions.add_argument('--cpus', type=int, default=1)
    extension = sub.add_parser('native-genomewide-plan', help='Extend a completed rescue with candidate-first OrionGeno evaluation')
    extension.add_argument('--previous-output', type=Path, required=True)
    extension.add_argument('--output', type=Path, required=True)
    extension.add_argument('--producer-source', type=Path, help='Require validated reuse using this archived source instead of automatic discovery')
    extension.add_argument('--diagnostics', choices=('summary',), help='Convert legacy diagnostic tables to exportable summaries')
    extension.add_argument('--completed-output', type=Path, help='Import completed workers from the identical genomewide scientific scope')
    extension.add_argument('--completed-producer-source', type=Path, help='Archived source of those completed genomewide workers, if outside the output or its parent')
    extension = sub.add_parser('native-genomewide-prepare', help='Import the extension plan\'s frozen prepared and comparison stages')
    extension.add_argument('--output', type=Path, required=True)
    extension.add_argument('--cpus', type=int, default=1)
    self_parser = sub.add_parser("self-align", help="Internal LAST preparation preserving high-identity paralogs")
    self_parser.add_argument("--cpus", type=int, default=1)
    self_parser.add_argument("--cscore", type=float, default=0.7)
    replay = sub.add_parser('reclassify-plan', help='Freeze unchanged rescue evidence for current admission rules')
    replay.add_argument('--previous-output', type=Path, required=True)
    replay.add_argument('--producer-source', type=Path, required=True)
    replay.add_argument('--output', type=Path, required=True)
    replay = sub.add_parser('reclassify-prepare', help='Import verified, semantically unchanged prepared/comparison stages')
    replay.add_argument('--output', type=Path, required=True)
    replay.add_argument('--cpus', type=int, default=1)
    plan = sub.add_parser("plan", help="Freeze sources, five common references, nearest donors and self jobs")
    for name in ("cds-dir", "gff-dir", "genome-dir", "busco-dir", "tree", "output"):
        plan.add_argument("--" + name, type=Path, required=True)
    plan.add_argument("--protein-evidence", type=Path, help="Pinned Swiss-Prot and OMAmer decision configuration")
    plan.add_argument("--rrna-reference", type=Path, help="Local rRNA FASTA to screen donor CDS and new rescue paths")
    plan.add_argument("--common-references", type=int, default=5)
    plan.add_argument("--donor-plan", type=Path,
                      help="Frozen ordinary rescue plan defining donor-only sources and common references")
    plan.add_argument("--guide-tree-receipt", type=Path, help="Optional frozen pre-rescue BUSCO k-mer guide receipt")
    plan.add_argument("--nearest-references", type=int, default=3)
    plan.add_argument("--minimum-busco", type=float, default=90)
    short_cds.add_arguments(plan)
    plan.add_argument("--genetic-code", type=int, default=1)
    plan.add_argument('--transcriptome-assembly-dir', type=Path,
                      help='Known assembly-only species to omit from genomic rescue')
    plan.add_argument("--genetic-codes", type=Path)
    plan.add_argument("--species-profiles", type=Path, help="Explicit target-species prediction parameter overrides (TSV)")
    plan.add_argument("--feature", default="")
    plan.add_argument("--attribute", default="")
    plan.add_argument("--cscore", type=float, default=0.7)
    plan.add_argument("--min-anchors", type=int, default=4, help="Minimum anchors for pair comparisons; selfscan uses 4")
    plan.add_argument("--distance", type=int, default=20, help="Pair chaining distance; selfscan uses 20")
    plan.add_argument("--diagonal-bound", type=int, default=20)
    plan.add_argument("--max-interval", type=int, default=200000)
    plan.add_argument("--padding", type=int, default=0)
    plan.add_argument("--minimum-coverage", type=float, default=0.70,
                      help="Hard donor coverage floor; below broad coverage stronger identity is required")
    plan.add_argument("--minimum-broad-coverage", type=float, default=0.90,
                      help="Coverage at which minimum-identity suffices; 0 restores a fixed cutoff")
    plan.add_argument("--minimum-lower-coverage-identity", type=float, default=0.70,
                      help="Identity required below minimum-broad-coverage")
    plan.add_argument("--minimum-identity", type=float, default=0.5)
    plan.add_argument("--max-intron", type=int, default=20000)
    plan.add_argument("--model-repair-targets", type=Path,
                      help="Targeted donor search TSV: species,gene_id,donor,query")
    plan.add_argument("--genome-fallback", type=int, choices=(0, 1), default=1)
    plan.add_argument("--prediction-cache", type=Path, help="Previous rescue output. With rRNA screening, reuse only identical, verified whole-genome Miniprot searches")
    plan.add_argument("--oriongeno-inputs", type=Path, help="Native OrionGeno candidate and UTR TSV: species,gff,receipt")
    plan.add_argument('--oriongeno-genomewide', action='store_true',
                      help='Also evaluate every native coding path outside the original CDS annotation against all selected external donor proteins')
    plan.add_argument('--oriongeno-without-donor', action='store_true',
                      help='Also admit intact OrionGeno coding loci without requiring donor support')
    plan.add_argument("--annevo-inputs", type=Path, help="Source-bound native ANNEVO candidate TSV: species,gff,receipt; existing evidence/QC gates remain")
    plan.add_argument("--model-storage", choices=("compact", "legacy"), default="compact",
                      help="Versioned shared prediction storage, or explicit legacy JSON arrays")
    plan.add_argument("--diagnostics", choices=("summary", "full", "legacy"),
                      help="Summary (compact default), compressed full tables, or legacy plain tables")
    plan.add_argument("--retain-search-inputs", action="store_true",
                      help="Retain diagnostic and completed predictor FASTAs (default: regenerate on demand)")
    plan.add_argument("--max-genome-queries", type=int, default=20000)
    plan.add_argument("--unanchored-min-species", type=int, default=1)
    plan.add_argument("--terminal-max-extension", type=int, default=300)
    plan.add_argument("--terminal-max-unaligned-c-overhang", type=int, choices=(0, 1, 2), default=2)
    plan.add_argument("--gemoma-jar", type=Path, help="Optional GeMoMa refinement; requires Java and tblastn")
    plan.add_argument("--gemoma-java", default="java", help="Java executable compatible with the supplied GeMoMa jar")
    for name in ("prepare", "synteny", "rescue", "predict", "postprocess", "finalize", "run", "status", "qc",
                 "worker-complete", "qc-inputs", "export-search-inputs", "export-models", "export-diagnostics", "split-candidates"):
        cmd = sub.add_parser(name)
        cmd.add_argument("--output", type=Path, required=True)
        cmd.add_argument("--cpus", type=int, default=1, help="Predictor and full-checksum CPU budget")
        if name in {"rescue", "run", "predict"}:
            cmd.add_argument("--interval-workers", type=int, help="Concurrent independent intervals (default: cpus); total threads stay within cpus")
        if name in {"synteny", "run"}:
            cmd.add_argument("--comparison-cache", type=Path, help="Shared comparison cache (default: OUTPUT parent/gene_model_rescue_comparison_cache)")
        if name in {"prepare", "synteny", "rescue", "predict", "postprocess", "worker-complete", "qc-inputs", "split-candidates"}:
            cmd.add_argument("--task-index", type=int, help="One-based frozen job/species index; omit to run all")
        if name in {"export-search-inputs", "export-models", "export-diagnostics"}:
            cmd.add_argument("--task-index", type=int, required=True, help="One-based frozen species index")
            cmd.add_argument("--destination", type=Path, required=True, help="New export directory; producer files are untouched")
        if name == "export-diagnostics":
            cmd.add_argument("--candidate", action="append", default=[], help="Export only this candidate ID; repeatable")
        if name == "export-search-inputs":
            cmd.add_argument("--combined", action="store_true", help="Also recreate repeated regions.fa/queries.fa diagnostics")
        if name == "qc":
            cmd.add_argument("--busco-dir", type=Path, required=True)
    return p


def main():
    p = parser()
    args = p.parse_args()
    if args.command == 'oriongeno-extend':
        import rescue_oriongeno_admission
        if args.cpus < 1:
            p.error('cpus must be positive')
        rescue_oriongeno_admission.extend(args.previous_output, args.output, args.cpus)
        return
    if args.command == 'native-genomewide-plan':
        import rescue_native_genomewide
        plan = rescue_native_genomewide.build_plan(args.previous_output, args.output,producer_source=args.producer_source,
            completed_output=args.completed_output,completed_producer_source=args.completed_producer_source,
            compact_diagnostics=args.diagnostics == 'summary')
        request = plan['request']
        print(json.dumps({'species': len(plan['species']), 'native_genomewide': True,
                          'validated_evidence': 'admission_cache' in request,
                          'completed_workers': len(request.get('native_genomewide_worker_imports', {}).get('workers', {})),
                          'revalidation_reason': request.get('native_genomewide_parent', {}).get('validated_reuse_unavailable')}))
        return
    if args.command == "self-align":
        if args.cpus < 1 or not 0 < args.cscore <= 1:
            p.error("Invalid self alignment parameters")
        align_self(args.cpus, args.cscore)
        return
    if args.command == 'reclassify-plan':
        import rescue_admission_replay
        plan = rescue_admission_replay.build_plan(args.previous_output, args.producer_source, args.output)
        print(json.dumps({'species': len(plan['species']), 'comparisons': len(plan['synteny_jobs']),
                          'admission_replay': True}))
        return
    if args.command == "plan":
        if (args.common_references < 1 or args.nearest_references < 0 or not 0 <= args.minimum_busco <= 100
                or not 0 < args.cscore <= 1 or args.min_anchors < 2 or args.distance < 1
                or args.max_interval < 1 or args.padding < 0 or args.max_intron < 1 or args.diagonal_bound < 1
                or not 0 < args.minimum_coverage <= 1 or not 0 < args.minimum_identity <= 1
                or not 0 <= args.minimum_broad_coverage <= 1 or not 0 <= args.minimum_lower_coverage_identity <= 1
                or bool(args.feature) != bool(args.attribute)):
            p.error("Invalid rescue parameters")
        plan = build_plan(args)
        print(json.dumps({"species": len(plan["species"]), "comparisons": len(plan["synteny_jobs"]),
                          "common_references": plan["common_references"]}))
        return
    root = args.output.resolve()
    plan = load(root, inspect_only=args.command in {"export-search-inputs", "export-models", "export-diagnostics", "split-candidates"})
    if getattr(args, "cpus", 1) < 1:
        p.error("cpus must be positive")
    if args.command == 'native-genomewide-prepare':
        import rescue_native_genomewide
        rescue_native_genomewide.prepare(root, plan, args.cpus)
        return
    if args.command == 'reclassify-prepare':
        import rescue_admission_replay
        rescue_admission_replay.prepare(root, plan, args.cpus)
        return
    if getattr(args, "interval_workers", None) is not None and not 1 <= args.interval_workers <= args.cpus:
        p.error("interval-workers must be positive and no greater than cpus")
    if getattr(args, "task_index", None) is not None:
        count = len(plan["synteny_jobs"]) if args.command == "synteny" else len(plan["species"])
        if not 1 <= args.task_index <= count:
            p.error("task index outside frozen plan")
    if args.command == 'split-candidates':
        import rescue_split_replay
        names = [plan['species'][args.task_index - 1]] if args.task_index else plan['species']
        rescue_split_replay.publish(root, plan, names, args.cpus)
        return
    if args.command == "prepare":
        names = [plan["species"][args.task_index - 1]] if args.task_index else plan["species"]
        for name in names:
            prepared(root, plan, name, cpus=args.cpus)
        return
    if args.command == "export-search-inputs":
        print(export_worker_inputs(root, plan, plan["species"][args.task_index - 1], args.destination,
                                   combined=args.combined, cpus=args.cpus))
        return
    if args.command == "export-diagnostics":
        name = plan["species"][args.task_index - 1]
        print(export_worker_diagnostics(root, plan, name, args.destination, args.cpus, candidates=set(args.candidate)))
        return
    if args.command == "export-models":
        destination = export_destination(root, args.destination)
        name = plan["species"][args.task_index - 1]
        directory = root / "rescued" / name
        if not verified(directory, rescue_key(root, plan, name), hash_workers=args.cpus):
            raise ValueError("Legacy export requires a complete verified rescue")
        export_legacy_models(directory, destination, directory=True)
        print(destination)
        return
    if args.command == "qc-inputs":
        indices = [args.task_index] if args.task_index is not None else range(1, len(plan["species"]) + 1)
        for row in qc_work_items(root, plan, indices, hash_workers=args.cpus):
            print(*row, sep="\t")
    if args.command == "status":
        pending_pairs = []
        for job in plan["synteny_jobs"]:
            try:
                complete = verified(root / "synteny" / job["id"], comparison_key(root, job), hash_workers=args.cpus)
            except (OSError, ValueError):
                complete = False
            if not complete:
                pending_pairs.append(job["index"])
        pending_species = []
        for i, n in enumerate(plan["species"], 1):
            try:
                complete = verified(root / "rescued" / n, rescue_key(root, plan, n), hash_workers=args.cpus)
            except (OSError, ValueError):
                complete = False
            if not complete or pending_pairs:
                pending_species.append(i)
        print(json.dumps({"synteny_tasks": pending_pairs, "rescue_tasks": pending_species}))
    if args.command == "worker-complete":
        if not args.task_index or not 1 <= args.task_index <= len(plan["species"]):
            p.error("Worker index outside frozen plan")
        name = plan["species"][args.task_index - 1]
        complete_worker(root, plan, name, args.cpus)
    if args.command == "qc":
        finalize(root, plan, hash_workers=args.cpus)
        files = {n: args.busco_dir / (n + ".busco.short.txt") for n in plan["species"]}
        def current_key():
            return {"plan": plan_digest(root, plan), "augmented": digest(root / "augmented" / "receipt.json"),
                    "inputs": digest(root / "augmented" / "inputs.tsv"), "busco": digest_paths(files.values())}
        key = current_key()
        rows = table(root / "augmented" / "inputs.tsv")
        def build(tmp):
            report = []
            for row in rows:
                before = plan["request"]["sources"][row["species"]]["quality"]
                after = busco_quality(files[row["species"]])
                if any(before[k] != after[k] for k in COMPARABLE_QUALITY):
                    raise ValueError("Post-rescue BUSCO must use the initial lineage/version/mode/dataset date/marker count")
                report.append((row["species"], row["rescued_models"], before["complete_pct"], after["complete_pct"],
                               after["complete_pct"] - before["complete_pct"]))
            write_tsv(tmp / "before_after.tsv", ("species", "rescued_models", "busco_before_pct", "busco_after_pct", "delta_pct"), report)
        stage(root, Path("qc_report"), key, build, lambda: require_same_key(key, current_key()))
    if args.command in {"synteny", "run"}:
        indices = [args.task_index] if getattr(args, "task_index", None) else range(1, len(plan["synteny_jobs"]) + 1)
        for index in indices:
            synteny(root, plan, index, args.cpus, args.comparison_cache)
    # The per-target and cohort exports consume the same immutable worker
    # receipts. Retain their full first verification for this command.
    proof = (ReceiptSnapshot(lambda directory, key: verified(directory, key, hash_workers=args.cpus))
             if args.command == "run" else contextlib.nullcontext())
    index_context = contextlib.nullcontext()
    if args.command in {"run", "predict", "postprocess", "rescue", "finalize"} and len(plan["species"]) == 1:
        from gene_model_catalog import target_genome_index
        index_context = target_genome_index(plan["request"]["sources"][plan["species"][0]]["genome"])
    with proof as dependencies, index_context:
        if args.command in {"rescue", "run", "predict", "postprocess"}:
            indices = [args.task_index] if getattr(args, "task_index", None) else range(1, len(plan["species"]) + 1)
            # One verification boundary per command. Recheck the inventory
            # and file identities for every species and before publication.
            phase = args.command if args.command in {"predict", "postprocess"} else "all"
            decision = None
            for index in indices:
                if not 1 <= index <= len(plan["species"]):
                    p.error("rescue task index outside frozen plan")
                name = plan["species"][index - 1]
                if phase != "predict" and decision is None and plan["request"].get("protein_decision"):
                    decision = protein_policy.from_plan(plan["request"]["protein_decision"], root, args.cpus)
                rescue(root, plan, name, args.cpus, getattr(args, "interval_workers", None),
                       phase=phase, protein_evidence=decision)
                if phase != "predict":
                    finalize(root, plan, [name], Path("effective") / name, hash_workers=args.cpus,
                         dependencies=dependencies)
        if args.command in {"finalize", "run"}:
            finalize(root, plan, hash_workers=args.cpus, dependencies=dependencies)
            if plan['request'].get('oriongeno'):
                import rescue_split_replay
                rescue_split_replay.publish(root, plan, plan['species'], args.cpus)


if __name__ == "__main__":
    main()
