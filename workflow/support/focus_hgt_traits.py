#!/usr/bin/env python3
"""Return an existing HGT event cohort to observed category-1 recipient targets."""

import argparse
import csv
import hashlib
import json
import math
import os
import re
import shutil
import tempfile
from collections import defaultdict
from pathlib import Path

import pandas
from hgt_species_tree import event_species_branch, read_species_tree
from plot_hgt_summary import DEFAULT_TRANSFER_ARROW_ALPHA, validate_transfer_arrow_alpha
from species_trait_contract import select_foreground_traits
from species_trait_schema import schema_path, schema_payload, trait_value_types

VERSION = 1
MISSING = {"", ".", "na", "nan", "none", "null"}
EVENT_REQUIRED = {"event_id", "orthogroup", "generax_transfer", "generax_donor_node", "generax_recipient_node"}
LINK_REQUIRED = {"event_id", "orthogroup", "gene_id", "gene_species", "side", "eligible_for_context"}
FOCUS_FIELDS = ["focus_trait", "focus_category", "focus_recipient_basis", "focus_ancestral_state_inferred"]
PAIR_FIELDS = ["generax_donor_node", "generax_recipient_node", "event_count", "orthogroup_count",
               "event_ids", "orthogroups", "donor_clade_tip_labels", "recipient_clade_tip_labels",
               "analysis_donor_node", "analysis_recipient_node"]


def digest(path):
    sha = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            sha.update(block)
    return sha.hexdigest()


def key(value):
    return str(value).strip().replace(" ", "_")


def category_one(value):
    text = str(value).strip()
    if text.lower() in MISSING:
        return None
    try:
        numeric = float(text)
    except ValueError:
        return 0
    return int(math.isfinite(numeric) and numeric == 1)


def binary_value(value):
    text = str(value).strip()
    if text.lower() in MISSING:
        return None
    try:
        numeric = float(text)
    except ValueError:
        raise ValueError(f"Invalid binary trait value: {value!r}") from None
    if numeric not in (0, 1):
        raise ValueError(f"Invalid binary trait value: {value!r}")
    return int(numeric)


def focused_traits(path):
    kinds = trait_value_types(path)
    frame, audit = select_foreground_traits(path, allow_empty=True)
    identifiers = frame.iloc[:, 0].map(key)
    if identifiers.eq("").any() or identifiers.duplicated().any():
        raise ValueError("Species traits require unique nonempty species IDs, including aliases")
    selected, reports = {}, []
    for name in frame.columns[1:]:
        kind = kinds[name]
        values = frame[name].tolist()
        reason = ""
        if kind in {"numeric", "text"}:
            reason = "declared_" + kind
        elif kind == "unspecified":
            try:
                parsed = [binary_value(value) for value in values]
                if all(value is None for value in parsed):
                    reason = "no_observed_binary_values"
            except ValueError:
                reason = "not_an_implicit_binary_trait"
        elif kind == "binary":
            parsed = [binary_value(value) for value in values]
        else:
            parsed = [category_one(value) for value in values]
        if not reason:
            selected[name] = dict(zip(identifiers, parsed, strict=True))
        reports.append(dict(trait=name, value_type=kind, status="excluded" if reason else "selected", reason=reason))
    return selected, reports, audit


def read_tsv(path, required=()):
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        if not fields or len(fields) != len(set(fields)) or not set(required) <= set(fields):
            raise ValueError(f"Missing or duplicate required TSV columns: {path}")
        rows = []
        for row in reader:
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"Malformed TSV row: {path}")
            rows.append(row)
    return fields, rows


def write_tsv(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows({name: row.get(name, "") for name in fields} for row in rows)


def safe_names(names):
    result = {}
    used = set()
    for name in sorted(names):
        token = re.sub(r"[^A-Za-z0-9_.-]+", "_", name).strip("._")[:100] or "target"
        if token in used:
            token += "_" + hashlib.sha256(name.encode()).hexdigest()[:12]
        if token in used:
            raise ValueError("Ambiguous output target names")
        used.add(token)
        result[name] = token
    return result


def add_clade_labels(events, fields, nodes):
    for side in ("donor", "recipient"):
        for suffix in ("clade_tip_labels", "clade_tip_count"):
            name = f"{side}_{suffix}"
            if name not in fields:
                fields.append(name)
        for event in events:
            tips = nodes.get(event_species_branch(event, side), ())
            if not tips:
                continue
            if event.get(f'analysis_{side}_node') and event.get(f'{side}_descendant_species'):
                observed = {key(tip) for tip in event[f'{side}_descendant_species'].split(';') if tip.strip()}
                if observed != set(tips):
                    raise ValueError('Mapped event descendants disagree with the analysis species tree')
            if f"{side}_clade_tip_labels" in event:
                existing = {key(tip) for tip in event[f"{side}_clade_tip_labels"].split(";") if tip.strip()}
                if existing != set(tips):
                    raise ValueError("Event clade tips disagree with the supplied analysis species tree")
                if f"{side}_clade_tip_count" in event and event[f"{side}_clade_tip_count"] != str(len(tips)):
                    raise ValueError("Event clade tip count disagrees with the analysis species tree")
            else:
                event[f"{side}_clade_tip_labels"] = "; ".join(tips)
                event[f"{side}_clade_tip_count"] = str(len(tips))


def export_bundle(directory, events, fields, links, link_fields, trait, trait_table, tree_path, plots, tip=None,
                  arrow_alpha=DEFAULT_TRANSFER_ARROW_ALPHA, render_tree=True):
    directory.mkdir(parents=True)
    write_tsv(directory / "events.tsv", fields, events)
    direct = [row for row in events if row["focus_recipient_basis"] == "observed_tip_category1"]
    ancestral = [row for row in events if row not in direct]
    write_tsv(directory / "direct_events.tsv", fields, direct)
    write_tsv(directory / "ancestral_recipient_events.tsv", fields, ancestral)
    event_ids = {row["event_id"] for row in events}
    selected_links = [row for row in links if row["event_id"] in event_ids]
    write_tsv(directory / "event_gene_links.tsv", link_fields, selected_links)
    counts = {}
    for side in ("donor", "recipient"):
        genes = defaultdict(list)
        for row in selected_links:
            if row["side"] == side and str(row["eligible_for_context"]).lower() in {"true", "1"}:
                if tip and side == "recipient" and key(row["gene_species"]) != tip:
                    continue
                genes[(row["orthogroup"], row["gene_id"])].append(row)
        rows = []
        event_identity = {"event_id", "branch_id", "node_name", "event_index", "generax_transfer",
                          "generax_donor_node", "generax_recipient_node"}
        gene_fields = [name for name in link_fields if name not in event_identity]
        for name in ("focus_event_ids", "focus_event_link_count"):
            if name in gene_fields:
                raise ValueError("Reserved focus gene column already exists")
        for _, group in sorted(genes.items()):
            row = {name: group[0][name] for name in gene_fields}
            row["focus_event_ids"] = "; ".join(sorted({g["event_id"] for g in group}))
            row["focus_event_link_count"] = str(len({g["event_id"] for g in group}))
            rows.append(row)
        write_tsv(directory / f"{side}_genes.tsv", gene_fields + ["focus_event_ids", "focus_event_link_count"], rows)
        counts[f"{side}_gene_count"] = len({gene_id for _, gene_id in genes})
    pairs = defaultdict(list)
    for row in events:
        pairs[(row["generax_donor_node"], row["generax_recipient_node"],
               event_species_branch(row, 'donor'), event_species_branch(row, 'recipient'))].append(row)
    pair_rows = []
    for (donor, recipient, analysis_donor, analysis_recipient), group in sorted(pairs.items()):
        pair_rows.append(dict(generax_donor_node=donor, generax_recipient_node=recipient,
                              analysis_donor_node=analysis_donor, analysis_recipient_node=analysis_recipient,
                              event_count=len(group), orthogroup_count=len({r["orthogroup"] for r in group}),
                              event_ids="; ".join(sorted(r["event_id"] for r in group)),
                              orthogroups="; ".join(sorted({r["orthogroup"] for r in group})),
                              donor_clade_tip_labels=group[0]["donor_clade_tip_labels"],
                              recipient_clade_tip_labels=group[0]["recipient_clade_tip_labels"]))
    write_tsv(directory / "branch_pairs.tsv", PAIR_FIELDS, pair_rows)
    summary = dict(event_count=len(events), direct_event_count=len(direct), ancestral_recipient_event_count=len(ancestral),
                   orthogroup_count=len({row["orthogroup"] for row in events}),
                   branch_pair_count=len({pair[2:] for pair in pairs}), **counts)
    (directory / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    if plots:
        from plot_hgt_summary import plot_transfer_tree

        plot_transfer_tree(pandas.DataFrame(events, columns=fields),
                           str(directory / "transfer_tree.pdf") if render_tree else "",
                           species_tree_path=str(tree_path), edges_tsv=str(directory / "transfer_edges.tsv"),
                           max_edges=0, species_trait_path=str(trait_table), highlight_trait=trait,
                           arrow_alpha=arrow_alpha)
    return summary


def build_focus(stage, event_path, link_path, tree_path, trait_path, plots=True,
                arrow_alpha=DEFAULT_TRANSFER_ARROW_ALPHA, gene_family_root="", gff_root='', filter_audit='',
                context_annotations='', require_shared_pfam=True, allow_both_no_pfam=False,
                mmseqs2_taxonomy_dir='', scaffold_taxonomy_dir='', direction_filter='off', species_taxonomy='', taxonomy_dbfile='',
                min_shared_pfam_coverage=0.5, require_length_ratio=True, min_length_ratio=0.5, loaded_rules=None,
                uniprot_fasta='', nonself_taxonomy_tsv=''):
    from focus_hgt_pfam import (
        binary_option,
        validate_length_ratio,
        validate_link_identity,
        validate_shared_pfam_coverage,
    )
    require_shared_pfam = binary_option(require_shared_pfam, 'require_shared_pfam')
    require_length_ratio = binary_option(require_length_ratio, 'require_length_ratio')
    allow_both_no_pfam = binary_option(allow_both_no_pfam, 'allow_both_no_pfam')
    min_shared_pfam_coverage = validate_shared_pfam_coverage(min_shared_pfam_coverage)
    min_length_ratio = validate_length_ratio(min_length_ratio)
    pair_filter_enabled = require_shared_pfam or require_length_ratio
    from focus_hgt_direction import DISABLED, filter_with_rules
    from focus_hgt_direction import EVENT_FIELDS as DIRECTION_FIELDS
    csv.field_size_limit(100_000_000)
    fields, events = read_tsv(event_path, EVENT_REQUIRED)
    link_fields, links = read_tsv(link_path, LINK_REQUIRED)
    ids = [event["event_id"] for event in events]
    if any(not value for value in ids) or len(ids) != len(set(ids)):
        raise ValueError("Duplicate or empty transfer event_id")
    events_by_id = {event["event_id"]: event for event in events}
    links = [row for row in links if row["event_id"] in events_by_id]
    identities = set()
    for row in links:
        identity = (row["event_id"], row["side"], row["gene_id"])
        if row["side"] not in {"donor", "recipient"} or identity in identities:
            raise ValueError("Duplicate or invalid event-gene link")
        identities.add(identity)
        event = events_by_id[row["event_id"]]
        validate_link_identity(event, row)
    tree = read_species_tree(tree_path)
    nodes = {key(node.name): tuple(sorted(key(tip.name) for tip in node.get_terminals()))
             for node in tree.find_clades() if node.name is not None}
    terminals = {key(tip.name) for tip in tree.get_terminals()}
    for row in links:
        if str(row.get('eligible_for_context', '')).lower() in {'true', '1'}:
            event = events_by_id[row['event_id']]
            branch = event_species_branch(event, row['side'])
            species = key(row.get('gene_species', ''))
            if branch in nodes and species not in nodes[branch]:
                raise ValueError('Eligible context gene is outside its species branch: ' + row['gene_id'])
            if row.get('lineage_status', 'retained') != 'retained':
                raise ValueError('Eligible context gene does not have a retained transfer lineage')
    add_clade_labels(events, fields, nodes)
    if set(FOCUS_FIELDS) & set(fields):
        raise ValueError("Reserved focus columns already exist in event input")
    if set(DIRECTION_FIELDS) & set(fields):
        raise ValueError('Reserved direction filter columns already exist in event input')
    from focus_hgt_origin import EVENT_FIELDS as ORIGIN_EVENT_FIELDS
    from focus_hgt_origin import GENE_FIELDS as ORIGIN_GENE_FIELDS
    from focus_hgt_origin import PAIR_FIELDS as ORIGIN_PAIR_FIELDS
    from focus_hgt_origin import OriginEvidence, annotate_origin
    if set(ORIGIN_EVENT_FIELDS) & set(fields):
        raise ValueError('Reserved origin review columns already exist in event input')
    cohort, output_fields, pfam_report = events, fields, {}
    origin_evidence = OriginEvidence(links, mmseqs2_taxonomy_dir, scaffold_taxonomy_dir, species_taxonomy)
    pairs, genes = [], []
    if pair_filter_enabled:
        from focus_hgt_pfam import EVENT_FIELDS, GENE_FIELDS, PAIR_FIELDS, filter_events
        if set(EVENT_FIELDS) & set(fields):
            raise ValueError("Reserved Pfam filter columns already exist in event input")
        # Trait-independent pair filtering is evaluated ONCE over the supplied cohort.
        # Every trait then selects category-1 recipients from this same set.
        cohort, domain_events, pairs, genes, sources = filter_events(
            events, links, gene_family_root, allow_both_no_pfam=allow_both_no_pfam,
            min_shared_pfam_coverage=min_shared_pfam_coverage,
            require_shared_pfam=require_shared_pfam, require_length_ratio=require_length_ratio,
            min_length_ratio=min_length_ratio)
        domain_events, pairs, genes, origin_report = annotate_origin(
            domain_events, pairs, genes, nodes, links=links, mmseqs2_taxonomy_dir=mmseqs2_taxonomy_dir,
            scaffold_taxonomy_dir=scaffold_taxonomy_dir, species_taxonomy=species_taxonomy, evidence=origin_evidence)
        output_fields = fields + EVENT_FIELDS + ORIGIN_EVENT_FIELDS
        pair_fields, gene_fields = PAIR_FIELDS + ORIGIN_PAIR_FIELDS, GENE_FIELDS + ORIGIN_GENE_FIELDS
        write_tsv(stage / 'pfam_events.tsv', output_fields, cohort)
        write_tsv(stage / 'pfam_event_audit.tsv', output_fields, domain_events)
        write_tsv(stage / 'pfam_pair_audit.tsv', pair_fields, pairs)
        write_tsv(stage / 'pfam_gene_audit.tsv', gene_fields, genes)
        pfam_report = dict(input_event_count=len(events), passed_event_count=len(cohort),
                           passed_orthogroup_count=len({r['orthogroup'] for r in cohort}),
                           compared_pair_count=len(pairs), source_sha256=sources,
                           min_shared_pfam_coverage=min_shared_pfam_coverage,
                           require_shared_pfam=require_shared_pfam, require_length_ratio=require_length_ratio,
                           min_length_ratio=min_length_ratio,
                           length_ratio_definition='shorter_query_protein_length_aa_divided_by_longer_query_protein_length_aa_on_same_pair',
                           coverage_definition='union_shared_query_domain_intervals_aa_divided_by_query_length_aa_on_both_genes_of_same_pair',
                           attention_flags_are_exclusion_criteria=False,
                           scope='shared_input_cohort_before_trait_selection')
        origin_events = domain_events
    else:
        cohort, _, _, origin_report = annotate_origin(
            cohort, pairs, genes, nodes, links=links, mmseqs2_taxonomy_dir=mmseqs2_taxonomy_dir,
            scaffold_taxonomy_dir=scaffold_taxonomy_dir, species_taxonomy=species_taxonomy, evidence=origin_evidence)
        output_fields = fields + ORIGIN_EVENT_FIELDS
        origin_events = cohort
    write_tsv(stage / 'origin_event_audit.tsv', fields + (EVENT_FIELDS if pair_filter_enabled else []) + ORIGIN_EVENT_FIELDS,
              origin_events)
    audit_fields = output_fields
    pfam_cohort = cohort
    direction_report = {}
    if direction_filter not in DISABLED:
        cohort, direction_events, branch_audit, taxonomy_sha = filter_with_rules(
            cohort, nodes, species_taxonomy, direction_filter, loaded_rules)
        output_fields = output_fields + DIRECTION_FIELDS
        write_tsv(stage / 'direction_events.tsv', output_fields, cohort)
        write_tsv(stage / 'direction_event_audit.tsv', output_fields, direction_events)
        write_tsv(stage / 'direction_species_branches.tsv', list(branch_audit[0]), branch_audit)
        direction_report = dict(input_event_count=len(pfam_cohort), passed_event_count=len(cohort),
                                passed_orthogroup_count=len({r['orthogroup'] for r in cohort}),
                                excluded_event_count=sum(r['direction_filter_status'] == 'excluded_direction' for r in direction_events),
                                withheld_event_count=sum(r['direction_filter_status'] == 'withheld' for r in direction_events),
                                species_taxonomy_sha256=taxonomy_sha, scope='after_pfam_before_trait_selection')
        if loaded_rules is not None:
            rules, rules_sha = loaded_rules
            direction_report['rules_sha256'] = rules_sha
            (stage / 'direction_rules.json').write_text(json.dumps(rules, indent=2) + '\n')
    output_fields = output_fields + FOCUS_FIELDS
    traits, reports, audit = focused_traits(trait_path)
    trait_dirs = safe_names(traits)
    write_tsv(stage / "trait_selection.tsv", ["trait", "value_type", "status", "reason"], reports)
    index, gene_trees, figures, pfam_reports = [], {}, {}, {}
    for trait, values in traits.items():
        positive = {species for species, value in values.items() if value == 1}
        if positive - terminals:
            raise ValueError(f"Category-1 species absent from analysis species tree: {sorted(positive - terminals)}")
        selected_nodes = {name for name, tips in nodes.items() if tips and set(tips) <= positive}
        root = stage / "traits" / trait_dirs[trait]
        root.mkdir(parents=True)
        indicator = root / "species_trait_category1.tsv"
        write_tsv(indicator, ["species", trait], [dict(species=species, **{trait: "" if value is None else value})
                                                  for species, value in values.items()])
        schema_path(indicator).write_bytes(schema_payload(indicator.read_bytes(), {trait: "binary"}))
        branch_rows = [dict(species_branch=name, branch_type="terminal" if name in terminals else "internal",
                            clade_tip_labels="; ".join(tips), descendant_tip_count=len(tips),
                            category1_tip_count=sum(values.get(tip) == 1 for tip in tips),
                            unknown_tip_count=sum(values.get(tip) is None for tip in tips),
                            selected=int(name in selected_nodes), ancestral_state_inferred=0)
                       for name, tips in nodes.items()]
        write_tsv(root / "species_branches.tsv", list(branch_rows[0]), branch_rows)
        selected, withheld = [], []
        for event in cohort:
            donor, recipient = event_species_branch(event, 'donor'), event_species_branch(event, 'recipient')
            if donor not in nodes or recipient not in nodes:
                reason = "species_branch_unmapped"
            elif event["generax_transfer"] != f"Y@{event['generax_donor_node']}@{event['generax_recipient_node']}":
                raise ValueError("Event transfer token disagrees with donor/recipient branch IDs")
            elif event.get("mapping_status", "matched") != "matched":
                reason = "event_mapping_unresolved"
            elif recipient not in selected_nodes:
                reason = "recipient_clade_not_all_observed_category1"
            else:
                row = dict(event, focus_trait=trait, focus_category="1", focus_ancestral_state_inferred="0",
                           focus_recipient_basis="observed_tip_category1" if recipient in terminals
                           else "all_descendant_tips_category1_no_ancestral_reconstruction")
                selected.append(row)
                continue
            withheld.append(dict(event_id=event["event_id"], reason=reason))
        write_tsv(root / "events_not_focused.tsv", ["event_id", "reason"], withheld)
        if pair_filter_enabled:
            # Keep the existing per-trait audit paths as a view of global
            # decisions, including failed events whose recipients have trait=1.
            trait_ids = {r['event_id'] for r in domain_events
                         if event_species_branch(r, 'recipient') in selected_nodes}
            write_tsv(root / 'pfam_event_audit.tsv', audit_fields + FOCUS_FIELDS,
                      [dict(r, focus_trait=trait, focus_category='1', focus_ancestral_state_inferred='0',
                            focus_recipient_basis='observed_tip_category1'
                            if event_species_branch(r, 'recipient') in terminals
                            else 'all_descendant_tips_category1_no_ancestral_reconstruction')
                       for r in domain_events if r['event_id'] in trait_ids])
            write_tsv(root / 'pfam_pair_audit.tsv', pair_fields, [r for r in pairs if r['event_id'] in trait_ids])
            write_tsv(root / 'pfam_gene_audit.tsv', gene_fields, [r for r in genes if r['event_id'] in trait_ids])
            pfam_reports[trait] = dict(pfam_report, category1_input_event_count=len(trait_ids),
                                      category1_passed_event_count=sum(r['event_id'] in trait_ids for r in pfam_cohort))
        if direction_filter not in DISABLED:
            write_tsv(root / 'direction_event_audit.tsv', output_fields,
                      [r for r in direction_events if event_species_branch(r, 'recipient') in selected_nodes])
        render_figures = plots and bool(gene_family_root)
        aggregate_root = root / 'all_category1'
        aggregate = export_bundle(aggregate_root, selected, output_fields, links, link_fields,
                                  trait, indicator, tree_path, plots and not render_figures,
                                  arrow_alpha=arrow_alpha, render_tree=False)
        if render_figures:
            from focus_hgt_gene_trees import export_gene_trees

            sequence_options = {name: path for name, path in (
                ('mmseqs2_taxonomy_dir', mmseqs2_taxonomy_dir), ('scaffold_taxonomy_dir', scaffold_taxonomy_dir),
                ('taxonomy_dbfile', taxonomy_dbfile), ('uniprot_fasta', uniprot_fasta),
                ('nonself_taxonomy_tsv', nonself_taxonomy_tsv)) if path}
            gene_trees[trait] = export_gene_trees(root / "all_category1/tree_plot", selected, links, gene_family_root,
                                                 gff_root=gff_root, context_annotations=context_annotations, **sequence_options)
            from focus_hgt_figures import export_figures
            from gene_family_output_store import GeneFamilyOutputStore, read_only_observation
            with read_only_observation():
                store = GeneFamilyOutputStore(gene_family_root)
                with store.read_snapshot():
                    analyzed = [name.removesuffix('_stat.branch.tsv') for name in store.file_names('stat_branch')
                                if name.endswith('_stat.branch.tsv')]
            inventory_missing = sorted({r['orthogroup'] for r in events} - set(analyzed))
            # An incomplete store cannot establish the total analyzed OG count.
            # Missing native plot inputs are audited, not another candidate filter.
            ids = {r['event_id'] for r in selected}
            figure_events = selected
            figures[trait] = export_figures(aggregate_root / 'plots', events, figure_events,
                                            [r for r in links if r['event_id'] in ids], tree, values,
                                            gene_family_root, trait, filter_audit=filter_audit,
                                            context_annotations=context_annotations, uniprot_fasta=uniprot_fasta,
                                            pfam_selected=pfam_cohort if pair_filter_enabled else None,
                                            pair_filter_label=('Event-pair ' + ' & '.join(
                                                ([f'Pfam >={100 * min_shared_pfam_coverage:g}% each query']
                                                 if require_shared_pfam else []) +
                                                ([f'length ratio >={min_length_ratio:g}'] if require_length_ratio else [])))
                                            if pair_filter_enabled else None,
                                            direction_selected=cohort if direction_filter not in DISABLED else None,
                                            direction_filter=direction_filter,
                                            analyzed_orthogroups=analyzed if not inventory_missing else None,
                                            overview_tree_options=dict(species_tree_path=str(tree_path),
                                                                       species_trait_path=str(indicator),
                                                                       edges_tsv=str(aggregate_root / 'transfer_edges.tsv'),
                                                                       arrow_alpha=arrow_alpha))
            figures[trait]['analysis_inventory_missing_event_families'] = inventory_missing
        index.append(dict(trait=trait, target="ALL_CATEGORY1", target_type="aggregate",
                          relative_path=str((root / "all_category1").relative_to(stage)), **aggregate))
        target_dirs = safe_names(selected_nodes)
        for target in sorted(selected_nodes):
            terminal = target in terminals
            selected_events = [row for row in selected if event_species_branch(row, 'recipient') == target
                               or (terminal and target in nodes[event_species_branch(row, 'recipient')])]
            destination = root / ("tips" if terminal else "internal_branches") / target_dirs[target]
            summary = export_bundle(destination, selected_events, output_fields, links, link_fields,
                                    trait, indicator, tree_path, plots, tip=target if terminal else None,
                                    arrow_alpha=arrow_alpha, render_tree=False)
            index.append(dict(trait=trait, target=target, target_type="tip" if terminal else "internal_branch",
                              relative_path=str(destination.relative_to(stage)), **summary))
    index_fields = ["trait", "target", "target_type", "relative_path", "event_count", "direct_event_count",
                    "ancestral_recipient_event_count", "orthogroup_count", "branch_pair_count", "donor_gene_count",
                    "recipient_gene_count"]
    write_tsv(stage / "index.tsv", index_fields, index)
    (stage / "README.txt").write_text(
        "HGT candidates focused on observed trait category 1\n\n"
        "The input event cohort and its existing support, direction, scaffold, quality and annotation fields are preserved.\n"
        "UFBoot is gene-tree branch support, not an HGT probability.\n"
        f"Require shared Pfam in a bilateral scaffold-supported event-gene pair: {require_shared_pfam}.\n"
        f"Minimum shared-Pfam query coverage on both genes of the same pair: {min_shared_pfam_coverage:g} (inclusive fraction).\n"
        f"Require protein length ratio in that same exact pair: {require_length_ratio}; minimum {min_length_ratio:g} (inclusive).\n"
        "Protein length ratio is shorter query length / longer query length in amino acids. Missing or nonpositive lengths cannot pass an enabled length rule.\n"
        "The length rule is enabled by default and works independently of the Pfam requirement. Disable only require_length_ratio to reproduce the preceding Pfam cohort; disable both requirements for the scaffold-only cohort.\n"
        "Coverage is the union of saved query-domain intervals / protein length in amino acids, not pairwise alignment coverage.\n"
        "Overlapping intervals count once. No new Pfam E-value threshold is applied to saved hits.\n"
        "Repeat/generic-binding-only matches, differing domain sets and proteins <100 aa receive review flags only; the configured length-ratio rule separately controls pair eligibility.\n"
        "Differing domain sets do not establish incorrect architecture; a short protein does not establish a partial gene model.\n"
        f"Allow both genes searched with no Pfam hits: {allow_both_no_pfam if require_shared_pfam else False}.\n"
        "The explicit bilateral no-hit opt-in is a coverage exception; its coverage stays unmeasured and it still requires measured lengths when the length rule is enabled.\n"
        "Pfam uses saved query RPS-BLAST accessions, never best-hit or neighbor annotations. Missing records cannot pass the no-hit exception.\n"
        "Enabled Pfam/length requirements are applied together to each exact pair once over the shared input cohort, followed by the optional species-branch direction filter, then category-1 trait selection.\n"
        f"Species-branch direction filter: {direction_filter}.\n"
        "Direction filtering is off by default (off; any remains an alias). custom uses hash-bound JSON donor/recipient selectors for taxonomy ranks, tip sets or exact branches.\n"
        "non_arthropoda_to_insecta requires all donor descendant tips outside Arthropoda and all recipient tips within Insecta.\n"
        "non_arthropoda_to_arthropoda instead requires all recipient descendant tips within Arthropoda. Taxonomy and trait are separate filtering-flow stages with their own event/orthogroup counts.\n"
        "Direction uses the analysis species tree and host-species taxonomy, never query MMseqs2 or best-hit proxies. Mixed, unknown and unmapped branches stay withheld.\n"
        "origin_event_audit.tsv and the pair/gene audits flag focal donor/recipient classification mismatch or unresolved evidence, and ancestor-donor ambiguity. These review flags do not remove events.\n"
        "Origin review compares the exact focal MMseqs2 query with host taxonomy; class-only and kingdom/domain mismatches remain distinct. Missing or higher-rank LCA evidence never counts as class agreement.\n"
        "Root direction event/branch audits retain classifications, excluded events and withholding reasons after Pfam.\n"
        "Root pfam_events.tsv and event/pair/gene audits preserve the shared decisions; per-trait audits are views of those decisions.\n"
        "Binary traits, categorical category 1, and schema-free observed 0/1 traits are selected automatically.\n"
        "Declared numeric/text traits and observation/quality columns are excluded. Missing traits stay unknown.\n"
        "Internal recipient branches qualify only when every descendant tip has observed category 1. This is not ancestral reconstruction.\n"
        "Per-tip direct_events.tsv contains transfers into that tip. ancestral_recipient_events.tsv contains qualifying ancestral-branch context.\n"
        "The same ancestral event can appear in multiple tip reports; aggregate event IDs count it once. Do not sum per-tip totals.\n"
        "Recipient gene tables in tip reports contain that tip's eligible event-linked genes. Donor gene tables preserve event-linked donor homologs.\n"
        "An empty table means no selected result in this input cohort, not biological absence of HGT.\n"
        "Aggregate figures are three single-page PDFs: filtering flow, annotated family/species distribution and donor/recipient counts.\n"
        "The two-page overview.pdf combines the filtering flow and the focused transfers on the species tree.\n"
        "Individual qualifying orthogroup PDFs have gg_gene_evolution panels on page 1 and genomic context on page 2.\n"
        "Per-recipient tips and internal branches retain tables and directed edge TSVs but have no separate tree PDF.\n"
        "When gene-family inputs are supplied, each trait aggregate's tree_plot/ contains native per-orthogroup gene-tree PDFs.\n"
        "Exact mapped transfer branches with individually passing scaffold background genes on both sides are marked.\n"
        "No additional UFB threshold is applied to the supplied cohort; missing support stays NA.\n"
        "See tree_plot/event_node_audit.tsv for every selected/withheld event and tree_plot/README.txt for the evidence profile.\n"
        "Scaffold background and shared-neighbor synteny are distinct evidence. Neither proves physical integration.\n")
    # Verify focal sources after all traits and renderers have finished, so an
    # early origin assessment cannot outlive its source snapshot unnoticed.
    origin_report.update(origin_evidence.finalize_report())
    return dict(schema_version=VERSION, source_event_count=len(events), trait_contract=audit,
                trait_selection=reports, result_index=index, plots=plots, transfer_arrow_alpha=arrow_alpha,
                plot_scope="trait_aggregate_only", gene_tree_plots=gene_trees, summary_figures=figures,
                require_shared_pfam=require_shared_pfam, allow_both_no_pfam=allow_both_no_pfam,
                min_shared_pfam_coverage=min_shared_pfam_coverage,
                require_length_ratio=require_length_ratio, min_length_ratio=min_length_ratio,
                pair_filter_enabled=pair_filter_enabled, pair_filter=pfam_report,
                origin_review=origin_report,
                pair_filter_criteria=(['shared_query_pfam_coverage'] if require_shared_pfam else [])
                + (['protein_length_ratio'] if require_length_ratio else []),
                pfam_filter=pfam_reports, shared_pfam_filter=pfam_report,
                direction_filter=direction_filter, shared_direction_filter=direction_report,
                filtering_order=['input_cohort'] + (['pfam_pair_filter'] if require_shared_pfam
                                                    else ['protein_length_pair_filter'] if require_length_ratio else [])
                + (['species_branch_direction_filter'] if direction_filter not in DISABLED else []) + ['trait_category1'])


def generate(event_path, link_path, tree_path, trait_path, output, plots=True,
             arrow_alpha=DEFAULT_TRANSFER_ARROW_ALPHA, gene_family_root="", gff_root='', filter_audit='',
             context_annotations='', require_shared_pfam=True, allow_both_no_pfam=False,
             mmseqs2_taxonomy_dir='', scaffold_taxonomy_dir='', direction_filter='off', species_taxonomy='', taxonomy_dbfile='',
             min_shared_pfam_coverage=0.5, require_length_ratio=True, min_length_ratio=0.5, direction_rules='',
             uniprot_fasta='', nonself_taxonomy_tsv=''):
    from focus_hgt_pfam import binary_option, validate_length_ratio, validate_shared_pfam_coverage
    require_shared_pfam = binary_option(require_shared_pfam, 'require_shared_pfam')
    require_length_ratio = binary_option(require_length_ratio, 'require_length_ratio')
    allow_both_no_pfam = binary_option(allow_both_no_pfam, 'allow_both_no_pfam')
    min_shared_pfam_coverage = validate_shared_pfam_coverage(min_shared_pfam_coverage)
    min_length_ratio = validate_length_ratio(min_length_ratio)
    arrow_alpha = validate_transfer_arrow_alpha(arrow_alpha)
    inputs = [Path(path).resolve() for path in (event_path, link_path, tree_path, trait_path)]
    from focus_hgt_direction import load_direction_rules
    rules_path = Path(direction_rules).resolve() if direction_rules else None
    loaded_rules = load_direction_rules(direction_filter, rules_path, species_taxonomy)
    if rules_path is not None:
        inputs.append(rules_path)
    if species_taxonomy:
        inputs.append(Path(species_taxonomy).resolve())
    if filter_audit and plots:
        inputs.append(Path(filter_audit).resolve())
    if context_annotations and plots and gene_family_root:
        inputs.append(Path(context_annotations).resolve())
    if nonself_taxonomy_tsv:
        if not (plots and gene_family_root and taxonomy_dbfile):
            raise ValueError('Non-self context taxonomy requires focused family plots and a taxonomy database')
        inputs.append(Path(nonself_taxonomy_tsv).resolve())
    if uniprot_fasta and plots and gene_family_root:
        inputs.append(Path(uniprot_fasta).resolve())
    if taxonomy_dbfile and plots and gene_family_root:
        inputs.append(Path(taxonomy_dbfile).resolve())
    for suffix in (".schema.json", ".metadata.json"):
        sidecar = Path(str(trait_path) + suffix)
        if sidecar.exists():
            inputs.append(sidecar.resolve())
    helper_root = Path(__file__).resolve().parent
    code = [helper_root / name for name in ("focus_hgt_traits.py", "plot_hgt_summary.py", "hgt_species_tree.py",
                                            "species_trait_contract.py", "species_trait_schema.py", "focus_hgt_direction.py", "focus_hgt_pfam.py", "focus_hgt_origin.py",
                                            "focus_hgt_gene_trees.py", "gene_family_output_store.py")]
    if gene_family_root and plots:
        code += [helper_root / name for name in ('focus_hgt_gene_trees.py', 'stat_branch2tree_plot.r', 'tree_plot_batch.r',
                                                'focus_hgt_context.py', 'focus_hgt_context_annotations.py',
                                                'focus_hgt_figures.py', 'gene_tree_plot_config.py', 'scaffold_taxonomy.py',
                                                'reformat_uniprot_diamond.py', 'hgt_tree_plot_legend.md')]
        code += sorted((helper_root / "treevis/R").glob("*.R"))
        if nonself_taxonomy_tsv:
            code.append(helper_root / 'focus_hgt_nonself_taxonomy.py')
    output = Path(output).absolute()
    # These directories are read inputs too. Replacing a managed report must
    # never remove curated family/GFF sources nested underneath it, even via aliases.
    protected = inputs + [Path(path).resolve() for path in (gene_family_root, gff_root, mmseqs2_taxonomy_dir,
                                                         scaffold_taxonomy_dir) if path]
    if output.is_symlink() or any(path == output.resolve() or output.resolve() in path.parents for path in protected):
        raise ValueError("Output must not replace or contain an input")
    if output.exists():
        manifest = output / "manifest.json"
        if not manifest.is_file() or json.loads(manifest.read_text()).get("schema_version") != VERSION:
            raise ValueError("Refusing to replace an unmanaged focused-results directory")
    before = {str(path): loaded_rules[1] if path == rules_path else digest(path) for path in inputs}
    code_before = {path.name: digest(path) for path in code}
    output.parent.mkdir(parents=True, exist_ok=True)
    stage = Path(tempfile.mkdtemp(prefix=".hgt-trait-focus-", dir=output.parent))
    backup = None
    try:
        manifest = build_focus(stage, *inputs[:4], plots=plots, arrow_alpha=arrow_alpha,
                               gene_family_root=gene_family_root, gff_root=gff_root, filter_audit=filter_audit,
                               context_annotations=context_annotations, require_shared_pfam=require_shared_pfam,
                               allow_both_no_pfam=allow_both_no_pfam, mmseqs2_taxonomy_dir=mmseqs2_taxonomy_dir,
                               min_shared_pfam_coverage=min_shared_pfam_coverage,
                               require_length_ratio=require_length_ratio, min_length_ratio=min_length_ratio,
                               scaffold_taxonomy_dir=scaffold_taxonomy_dir, direction_filter=direction_filter,
                               species_taxonomy=species_taxonomy, taxonomy_dbfile=taxonomy_dbfile, loaded_rules=loaded_rules,
                               uniprot_fasta=uniprot_fasta, nonself_taxonomy_tsv=nonself_taxonomy_tsv)
        if any(digest(path) != before[str(path)] for path in inputs):
            raise ValueError("Focused-analysis inputs changed during generation")
        if any(digest(path) != code_before[path.name] for path in code):
            raise ValueError("Focused-analysis code changed during generation")
        manifest["inputs_sha256"] = before
        manifest["code_sha256"] = code_before
        manifest["outputs_sha256"] = {str(path.relative_to(stage)): digest(path)
                                      for path in sorted(stage.rglob("*")) if path.is_file()}
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        if output.exists():
            backup = Path(tempfile.mkdtemp(prefix=".hgt-trait-focus-backup-", dir=output.parent))
            backup.rmdir()
            os.replace(output, backup)
        try:
            os.replace(stage, output)
        except BaseException:
            if backup is not None:
                os.replace(backup, output)
                backup = None
            raise
        if backup is not None:
            shutil.rmtree(backup)
        return manifest
    finally:
        if stage.exists():
            shutil.rmtree(stage)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--event_tsv", required=True)
    parser.add_argument("--event_gene_tsv", required=True)
    parser.add_argument("--species_tree", required=True)
    parser.add_argument("--species_trait", required=True)
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--plots", choices=("0", "1"), default="1")
    parser.add_argument("--gene_family_root", default="",
                        help="Existing raw/ZIP-backed family outputs for scaffold-supported category-1 gene-tree PDFs")
    parser.add_argument('--gff_info_root', default='', help='Existing per-species gff_info TSVs for context-page structures')
    parser.add_argument('--uniprot_fasta', default='', help='Existing Swiss-Prot reference FASTA for missing saved best-hit protein names; never downloads or changes hit assignments')
    parser.add_argument('--context_annotations_tsv', default='',
                        help='Existing per-gene product and best-hit taxonomy annotations for context pages')
    parser.add_argument('--mmseqs2_taxonomy_dir', default='', help='Existing raw MMseqs2 focal classifications for origin review and context pages')
    parser.add_argument('--scaffold_taxonomy_dir', default='', help='Existing per-gene host rank labels for origin review and context pages')
    parser.add_argument('--taxonomy_dbfile', default='', help='Existing read-only ETE taxonomy database for MMseqs2 kingdom-to-genus names')
    parser.add_argument('--nonself_taxonomy_tsv', default='', help='Display precomputed MMseqs2 classifications excluding each query species')
    parser.add_argument('--filter_audit_tsv', default='', help='Optional project event-level direction/support filtering audit (TSV or TSV.gz)')
    parser.add_argument('--require_shared_pfam', choices=('0', '1'), default='1',
                        help='Require a shared query Pfam in at least one bilateral scaffold-supported event-gene pair (default: 1)')
    parser.add_argument('--allow_both_no_pfam', choices=('0', '1'), default='0',
                        help='Allow a pair when both genes have explicit searched-no-hit records (default: 0; missing records never pass)')
    from focus_hgt_pfam import validate_length_ratio, validate_shared_pfam_coverage
    parser.add_argument('--min_shared_pfam_coverage', type=validate_shared_pfam_coverage, default=0.5,
                        help='Inclusive shared-domain query coverage required on BOTH proteins of the same pair (fraction 0..1; default: 0.5; 0 restores any shared Pfam)')
    parser.add_argument('--require_length_ratio', choices=('0', '1'), default='1',
                        help='Require measured protein lengths with an inclusive shorter/longer ratio in the same bilateral event-gene pair (default: 1; independent of Pfam)')
    parser.add_argument('--min_length_ratio', type=validate_length_ratio, default=0.5,
                        help='Inclusive shorter/longer protein length ratio for the same pair (fraction 0..1; default: 0.5)')
    from focus_hgt_direction import DIRECTION_CHOICES
    parser.add_argument('--direction_filter', choices=DIRECTION_CHOICES, default='off',
                        help='Optional host-species branch direction filter, applied after exact-pair criteria and before trait selection')
    parser.add_argument('--direction_rules', default='', help='JSON donor/recipient rules; requires --direction_filter custom')
    parser.add_argument('--species_taxonomy', default='', help='Existing species_taxonomy.tsv for direction filtering and focal origin review')
    parser.add_argument("--transfer_arrow_alpha", type=validate_transfer_arrow_alpha,
                        default=DEFAULT_TRANSFER_ARROW_ALPHA)
    args = parser.parse_args()
    manifest = generate(args.event_tsv, args.event_gene_tsv, args.species_tree, args.species_trait,
                        args.output_dir, plots=args.plots == "1", arrow_alpha=args.transfer_arrow_alpha,
                        gene_family_root=args.gene_family_root, gff_root=args.gff_info_root, filter_audit=args.filter_audit_tsv,
                        context_annotations=args.context_annotations_tsv, require_shared_pfam=args.require_shared_pfam == '1',
                        allow_both_no_pfam=args.allow_both_no_pfam == '1', mmseqs2_taxonomy_dir=args.mmseqs2_taxonomy_dir,
                        min_shared_pfam_coverage=args.min_shared_pfam_coverage,
                        require_length_ratio=args.require_length_ratio == '1', min_length_ratio=args.min_length_ratio,
                        scaffold_taxonomy_dir=args.scaffold_taxonomy_dir, taxonomy_dbfile=args.taxonomy_dbfile, direction_filter=args.direction_filter,
                        species_taxonomy=args.species_taxonomy, direction_rules=args.direction_rules,
                        uniprot_fasta=args.uniprot_fasta, nonself_taxonomy_tsv=args.nonself_taxonomy_tsv)
    print(json.dumps(dict(output_dir=str(Path(args.output_dir).resolve()), source_event_count=manifest["source_event_count"],
                          result_sets=len(manifest["result_index"])), indent=2))


if __name__ == "__main__":
    main()
