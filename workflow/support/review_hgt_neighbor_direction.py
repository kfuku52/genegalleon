#!/usr/bin/env python3
"""Review reverse-direction HGT candidates using saved, independent nearby transfers."""

import argparse
import csv
import json
from bisect import bisect_left, bisect_right
from collections import defaultdict
from pathlib import Path

from focus_hgt_direction import classify_custom_branches, read_rules
from focus_hgt_gene_trees import PROFILE, background_supported, number, validate_link_identity
from hgt_species_tree import event_species_branch, read_species_tree

EVENT_FIELDS = (
    'event_id', 'orthogroup', 'branch_id', 'node_name', 'event_index', 'generax_transfer',
    'generax_donor_node', 'generax_recipient_node', 'analysis_donor_node', 'analysis_recipient_node',
    'mapping_status', 'species_tree_mapping_status', 'support_generax_ufboot', 'support_status',
)
LINK_FIELDS = EVENT_FIELDS[:10] + (
    'side', 'gene_id', 'gene_species', 'eligible_for_context', 'lineage_status',
    'host_scaffold_status', 'host_scaffold_id', 'host_scaffold_locus_id', 'host_scaffold_count_unit',
) + tuple('host_scaffold_background_class_' + suffix for suffix in (
    'total_count', 'compatible_count', 'incompatible_count', 'unresolved_count',
    'classified_fraction', 'compatible_fraction',
))
AUDIT_FIELDS = (
    'profile', *EVENT_FIELDS, 'proposed_donor_node', 'proposed_recipient_node',
    'status', 'reason', 'focal_gene_id', 'focal_locus_id', 'supporting_orthogroups',
    'supporting_neighbors',
)


def select_columns(path, fields, event_ids=None):
    with Path(path).open(encoding='utf-8-sig', newline='') as handle:
        reader = csv.reader(handle, delimiter='\t')
        header = next(reader, [])
        if len(set(header)) != len(header) or not set(fields) <= set(header):
            raise ValueError(f'Missing or duplicate evidence columns in {path}')
        indices = [header.index(field) for field in fields]
        for row in reader:
            if len(row) != len(header):
                raise ValueError(f'Malformed TSV row in {path}:{reader.line_num}')
            if event_ids is None or row[indices[0]] in event_ids:
                yield dict(zip(fields, (row[i] for i in indices), strict=True))


def measured_support(row):
    value = number(row['support_generax_ufboot'])
    return value if row['support_status'] == 'measured' and value is not None and 0 <= value <= 100 else None


def matches(states, expected, donor, recipient):
    return (states.get(donor, {}).get('donor_status'),
            states.get(recipient, {}).get('recipient_status')) == expected


def categorize(event_path, nodes, profiles):
    groups = {name: {'forward': {}, 'reverse': {}} for name in profiles}
    seen = set()
    for event in select_columns(event_path, EVENT_FIELDS):
        event_id = event['event_id']
        if not event_id or event_id in seen:
            raise ValueError('Duplicate or empty event identity: ' + event_id)
        seen.add(event_id)
        if (event['mapping_status'], event['species_tree_mapping_status']) != ('matched', 'matched_external_tree'):
            continue
        if event['generax_transfer'] != f"Y@{event['generax_donor_node']}@{event['generax_recipient_node']}":
            raise ValueError('Transfer token disagrees with original branch identities: ' + event_id)
        donor, recipient = (event_species_branch(event, side) for side in ('donor', 'recipient'))
        if not event['analysis_donor_node'] or not event['analysis_recipient_node'] or donor == recipient:
            continue
        for name, (states, expected) in profiles.items():
            if matches(states, expected, donor, recipient):
                groups[name]['forward'][event_id] = event
            elif matches(states, expected, recipient, donor):
                # Nested species branches cannot independently establish opposite endpoints.
                if not set(nodes[donor]).intersection(nodes[recipient]):
                    groups[name]['reverse'][event_id] = event
    return groups


def read_eligible_links(path, events, nodes):
    seen, accepted = set(), defaultdict(lambda: defaultdict(list))
    for link in select_columns(path, LINK_FIELDS, events):
        event = events[link['event_id']]
        side = link['side']
        identity = (link['event_id'], side, link['gene_id'])
        if side not in {'donor', 'recipient'} or identity in seen:
            raise ValueError('Duplicate or invalid event-gene link')
        seen.add(identity)
        validate_link_identity(event, link)
        if not background_supported(link):
            continue
        if link['lineage_status'] != 'retained' or link['gene_species'] not in nodes[event_species_branch(event, side)]:
            raise ValueError('Scaffold-supported link is outside its retained lineage')
        accepted[link['event_id']][side].append(link)
    return accepted


def recipient_loci(root, wanted):
    result = {}
    fields = ('gene_id', 'chromosome', 'start', 'end', 'splice_mode')
    for species, genes in sorted(wanted.items()):
        if Path(species).name != species or species in {'.', '..'}:
            raise ValueError('Invalid species path component')
        path = Path(root) / f'{species}.gff_info.tsv'
        if not path.is_file():
            continue
        seen = set()
        for row in select_columns(path, fields, genes):
            gene = row['gene_id']
            if gene in seen:
                raise ValueError(f'Duplicate coordinate for {species}:{gene}')
            seen.add(gene)
            start, end = number(row['start']), number(row['end'])
            if row['splice_mode'] == 'cis' and start is not None and end is not None:
                if not (start.is_integer() and end.is_integer() and 1 <= start <= end):
                    raise ValueError(f'Invalid coordinate for {species}:{gene}')
                if row['chromosome']:
                    result[species, gene] = (row['chromosome'], int(start), int(end))
    return result


def loci_for(links, side, coordinates):
    if not links.get('recipient' if side == 'donor' else 'donor'):
        return
    for link in links.get(side, ()):
        span = coordinates.get((link['gene_species'], link['gene_id']))
        if span is None or link['host_scaffold_count_unit'] != 'gff_locus' or not link['host_scaffold_locus_id']:
            continue
        if span[0] != link['host_scaffold_id']:
            raise ValueError('GFF and scaffold evidence disagree for ' + link['gene_id'])
        yield dict(gene=link['gene_id'], locus=link['host_scaffold_locus_id'],
                   species=link['gene_species'], scaffold=span[0], start=span[1], end=span[2])


class FlankingTransfers:
    def __init__(self, witnesses):
        self.left = sorted(witnesses, key=lambda row: row['end'])
        self.left_ends = [row['end'] for row in self.left]
        self.right = sorted(witnesses, key=lambda row: row['start'])
        self.right_starts = [row['start'] for row in self.right]

    def within(self, start, end, max_gap):
        left = self.left[bisect_left(self.left_ends, start - max_gap):bisect_left(self.left_ends, start)]
        right = self.right[bisect_right(self.right_starts, end):bisect_right(self.right_starts, end + max_gap)]
        return left + right


def evaluate(name, group, links, coordinates, nodes, *, max_gap, min_anchors, min_anchor_ufboot):
    witnesses = defaultdict(list)
    for event_id, event in group['forward'].items():
        support = measured_support(event)
        if support is None or support < min_anchor_ufboot:
            continue
        pair = event_species_branch(event, 'donor'), event_species_branch(event, 'recipient')
        if set(nodes[pair[0]]).intersection(nodes[pair[1]]):
            continue
        for locus in loci_for(links.get(event_id, {}), 'recipient', coordinates):
            witnesses[pair, locus['species'], locus['scaffold']].append(
                dict(locus, event_id=event_id, orthogroup=event['orthogroup'], ufboot=support))
    indices = {key: FlankingTransfers(rows) for key, rows in witnesses.items()}
    for event_id, event in group['reverse'].items():
        pair = event_species_branch(event, 'recipient'), event_species_branch(event, 'donor')
        candidates = []
        for focal in loci_for(links.get(event_id, {}), 'donor', coordinates):
            nearby = indices.get((pair, focal['species'], focal['scaffold']))
            by_locus = defaultdict(list)
            for witness in nearby.within(focal['start'], focal['end'], max_gap) if nearby else ():
                if witness['locus'] != focal['locus'] and witness['orthogroup'] != event['orthogroup']:
                    by_locus[witness['locus']].append(witness)
            # Ambiguous multi-family loci cannot establish independent anchors.
            supporting = sorted(
                (min(rows, key=lambda row: (row['event_id'], row['gene'])) for rows in by_locus.values()
                 if len({row['orthogroup'] for row in rows}) == 1),
                key=lambda row: (row['orthogroup'], row['locus']),
            )
            families = sorted({row['orthogroup'] for row in supporting})
            candidates.append((focal, families, supporting))
        focal, families, supporting = min(candidates, key=lambda item: (-len(item[1]), item[0]['gene']),
                                           default=({}, [], []))
        supported = len(families) >= min_anchors and measured_support(event) is not None
        reason = ('independent_forward_neighbor_families' if supported else
                  'no_bilateral_scaffold_supported_focal_coordinates' if not candidates else
                  'focal_ufboot_unmeasured' if measured_support(event) is None else 'insufficient_neighbor_families')
        yield dict(event, profile=name, proposed_donor_node=pair[0], proposed_recipient_node=pair[1],
                   status='neighbor_supported_reverse' if supported else 'withheld', reason=reason,
                   focal_gene_id=focal.get('gene', ''), focal_locus_id=focal.get('locus', ''),
                   supporting_orthogroups='; '.join(families),
                   supporting_neighbors=json.dumps(supporting, separators=(',', ':')))


def review(event_path, link_path, tree_path, taxonomy_path, gff_root, rules_paths, output, *,
           max_gap=20000, min_anchors=2, min_anchor_ufboot=95):
    if min_anchors < 1 or max_gap < 1 or not 0 <= min_anchor_ufboot <= 100:
        raise ValueError('Invalid neighbor evidence thresholds')
    csv.field_size_limit(max(csv.field_size_limit(), 100_000_000))
    tree = read_species_tree(tree_path)
    nodes = {node.name.strip().replace(' ', '_'): tuple(tip.name.strip().replace(' ', '_')
             for tip in node.get_terminals()) for node in tree.find_clades() if node.name}
    profiles, rules_hashes = {}, {}
    for path in map(Path, rules_paths):
        rules, rules_hashes[path.stem] = read_rules(path)
        if path.stem in profiles:
            raise ValueError('Duplicate profile name: ' + path.stem)
        states, _, _ = classify_custom_branches(nodes, rules, taxonomy_path)
        profiles[path.stem] = (states, tuple(rules[side].get('match', 'within') for side in ('donor', 'recipient')))
    groups = categorize(event_path, nodes, profiles)
    # Only cohorts containing reverse candidates need the large event-gene table.
    evidence_events = {event_id: row for group in groups.values() if group['reverse']
                       for cohort in group.values() for event_id, row in cohort.items()}
    links = read_eligible_links(link_path, evidence_events, nodes) if evidence_events else {}
    wanted = defaultdict(set)
    for group in groups.values():
        if not group['reverse']:
            continue
        for direction, side in (('forward', 'recipient'), ('reverse', 'donor')):
            for event_id in group[direction]:
                for link in links.get(event_id, {}).get(side, ()):
                    wanted[link['gene_species']].add(link['gene_id'])
    coordinates = recipient_loci(gff_root, wanted)
    rows = []
    summary = dict(max_gap_bp=max_gap, min_distinct_neighbor_orthogroups=min_anchors,
                   min_neighbor_ufboot=min_anchor_ufboot, scaffold_profile=PROFILE,
                   rules_sha256=rules_hashes, profiles={})
    for name, group in groups.items():
        decisions = list(evaluate(name, group, links, coordinates, nodes, max_gap=max_gap,
                                  min_anchors=min_anchors, min_anchor_ufboot=min_anchor_ufboot))
        passed = [row for row in decisions if row['status'] == 'neighbor_supported_reverse']
        forward_families = {row['orthogroup'] for row in group['forward'].values()}
        summary['profiles'][name] = dict(forward_events=len(group['forward']), forward_orthogroups=len(forward_families),
                                         reverse_events_reviewed=len(decisions), reverse_events_supported=len(passed),
                                         combined_orthogroups=len(forward_families | {row['orthogroup'] for row in passed}))
        rows.extend(decisions)

    output = Path(output)
    output.mkdir(parents=True)
    with (output / 'reverse_neighbor_audit.tsv').open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, AUDIT_FIELDS, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    (output / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n', encoding='utf-8')
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ('events', 'event-genes', 'species-tree', 'gff-root', 'output'):
        parser.add_argument('--' + flag, required=True)
    parser.add_argument('--species-taxonomy', default='')
    parser.add_argument('--rules', action='append', required=True, help='Existing custom direction rule JSON; repeat for different profiles')
    parser.add_argument('--max-gap-bp', type=int, default=20000)
    parser.add_argument('--min-neighbor-orthogroups', type=int, default=2)
    parser.add_argument('--min-neighbor-ufboot', type=float, default=95)
    args = parser.parse_args()
    review(args.events, args.event_genes, args.species_tree, args.species_taxonomy, args.gff_root, args.rules,
           args.output, max_gap=args.max_gap_bp, min_anchors=args.min_neighbor_orthogroups,
           min_anchor_ufboot=args.min_neighbor_ufboot)


if __name__ == '__main__':
    main()
