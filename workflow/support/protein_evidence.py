"""Sequence-keyed Swiss-Prot and OMAmer evidence for genomic model decisions."""
import argparse
import csv
import hashlib
import importlib.metadata
import json
import math
import re
import shutil
import sqlite3
import subprocess
import tempfile
from collections import Counter
from contextlib import closing
from pathlib import Path

if __package__:
    from . import rescue_swissprot_evidence as swiss
    from .input_generation_array_state import FreshDigestBatch, atomic_json
else:
    import rescue_swissprot_evidence as swiss
    from input_generation_array_state import FreshDigestBatch, atomic_json

STRONG = dict(swiss.DEFAULTS, evalue=1e-10, query_coverage=.8, target_coverage=.8)
MIN_IDENTITY_PCT = 35
OMA = dict(min_length=6, min_overlap=.8, min_ratio=.8, max_ratio=1.25)
SEARCH_SCOPES = ('decision', 'full')
NOT_SEARCHED = 'not_searched'
TE_REASON = 'strong_swissprot_te_only'
SPLIT_BASIS = 'oriongeno_reciprocal_boundaries_swissprot_omamer'
ABSTENTIONS = frozenset({'missing_paired_protein_hit', 'insufficient_full_length_homology',
                         'unverified_first_terminus', 'unverified_second_terminus', 'ambiguous_flanks'})


def sequence_key(protein):
    return hashlib.sha256(protein.encode('ascii')).hexdigest()


def _decision_only(evidence):
    return getattr(evidence, 'search_scope', 'full') == 'decision'


def _unassessed_hog(reason=NOT_SEARCHED):
    return dict(qseqlen=None, hog=None, root=None, intact=False if reason == 'too_short' else None, reason=reason)


def _normalize(protein):
    sequence = protein.removesuffix('*')
    if not re.fullmatch('[A-Z]+', sequence):
        raise ValueError('Invalid evidence protein')
    return sequence


def swiss_support(hits):
    """Keep the ordinary competitive category and require independent stronger floors for action."""
    group, accessions = swiss.classify(hits, swiss.DEFAULTS)
    strong, qualified = swiss.classify([h for h in hits if h['identity_pct'] >= MIN_IDENTITY_PCT], STRONG)
    diagnostic = swiss.diagnostics(hits, swiss.DEFAULTS)
    supported = set(accessions) & set(qualified)
    reported = set(accessions) | set(qualified)
    fields = ('accession', 'annotation_group', 'te_annotation_basis', 'bits', 'evalue', 'identity_pct',
              'paired_residues', 'query_coverage', 'target_coverage')
    return dict(group=group, accessions=accessions, **diagnostic,
                strong=strong if group == strong and supported else None,
                strong_accessions=qualified,
                hits=[{k: h[k] for k in fields} for h in hits if h['accession'] in reported])


def _unassessed(sequence):
    reason = 'too_short' if len(sequence) < OMA['min_length'] else NOT_SEARCHED
    return dict(protein_sha256=sequence_key(sequence), length=len(sequence),
                swissprot=dict(swiss_support([]), group='not_assessed', no_support_reason=reason),
                omamer=_unassessed_hog(reason))


def read_omamer(path, queries):
    """Read the single best assignment per query, including explicit no-assignment rows."""
    result = {}
    with path.open() as handle:
        lines = (line.lstrip('!# ') for line in handle if line.strip() and
                 (not line.startswith(('!', '#')) or line.lstrip('!# ').startswith('qseqid\t')))
        reader = csv.DictReader(lines, delimiter='\t')
        fields = reader.fieldnames or []
        medians = {'subfamily_medianseqlen', 'hog_median_len', 'hog_median_seq_len', 'hog_median_length'}.intersection(fields)
        overlaps = {'qseq_overlap', 'overlap'}.intersection(fields)
        if (len(set(fields)) != len(fields) or not {'qseqid', 'hogid', 'qseqlen'} <= set(fields)
                or len(medians) != 1 or len(overlaps) != 1):
            raise ValueError('Invalid OMAmer search header')
        median, = medians
        overlap_field, = overlaps
        for row in reader:
            q = row['qseqid']
            if q not in queries or q in result or None in row or None in row.values():
                raise ValueError('Unknown, duplicate or malformed OMAmer query')
            length = len(queries[q])
            hog = row['hogid']
            unassigned = hog.lower() in ('na', 'n/a', 'nan', '-')
            reported = None if unassigned and row['qseqlen'].lower() in ('na', 'n/a') else int(row['qseqlen'])
            if reported is not None and reported not in (length, length + 1):
                raise ValueError('OMAmer query length mismatch')
            if unassigned:
                result[q] = dict(qseqlen=reported, hog=None, root=None, intact=False, reason='no_hog')
                continue
            match = re.fullmatch(r'(HOG:[A-Za-z]*[0-9]+)(?:\.[0-9A-Za-z]+)*(?:_[0-9]+)?', hog)
            overlap, size = float(row[overlap_field]), float(row[median])
            if not match or not 0 <= overlap <= 1 or not math.isfinite(size) or size <= 0:
                raise ValueError('Invalid OMAmer HOG or measurements')
            ratio = length / size  # OMAmer 2.1 counts an extra delimiter in qseqlen.
            reason = ('low_overlap' if overlap < OMA['min_overlap'] else 'short' if ratio < OMA['min_ratio']
                      else 'long' if ratio > OMA['max_ratio'] else 'intact')
            result[q] = dict(qseqlen=reported, hog=hog, root=match[1], overlap=overlap, median_length=size,
                             length_ratio=ratio, intact=reason == 'intact', reason=reason)
    if result.keys() != queries.keys():
        raise ValueError('Incomplete OMAmer search results')
    return result


def database_pins(prefix, metadata, db, boundary):
    members = swiss.database_files(prefix)
    hashes = boundary.read([*members, metadata, db])
    files = {str(p)[len(str(prefix)):]: hashes[str(p)] for p in members}
    files['metadata'] = hashes[str(metadata)]
    return dict(swissprot_sha256=swiss.encoded_hash(files), omamer_sha256=hashes[str(db)])


def tool_identity(name, proof):
    executable = shutil.which(name)
    if not executable:
        raise ValueError('Required evidence executable missing: ' + name)
    sha = proof.read([executable])[executable]
    version = (subprocess.check_output([name, 'version'], text=True).strip() if name == 'mmseqs'
               else importlib.metadata.version(name))
    return dict(version=version, sha256=sha)


class ProteinEvidence:
    """One pinned database pair and one fresh verification boundary across target batches."""

    def __init__(self, config, cpus=1, *, roots=()):
        self.proof = FreshDigestBatch()
        config = Path(config).resolve(strict=True)
        self.proof.read([config])
        data = json.loads(config.read_text())
        required = {'swissprot_prefix', 'swissprot_metadata', 'omamer_db', 'cache',
                    'swissprot_sha256', 'omamer_sha256', 'memory_gb'}
        if not isinstance(data, dict) or set(data) - {'search_scope'} != required:
            raise ValueError('Expected the pinned protein evidence configuration')
        self.search_scope = data.get('search_scope', 'full')
        if self.search_scope not in SEARCH_SCOPES:
            raise ValueError('Expected search_scope to be decision or full')
        self.cpus, self.memory = cpus, data['memory_gb']
        if any(type(x) is not int or x < 1 for x in (self.cpus, self.memory)):
            raise ValueError('Positive CPUs and memory required')
        self.prefix, self.metadata, self.db, self.cache = (
            Path(data[field]).resolve() for field in ('swissprot_prefix', 'swissprot_metadata', 'omamer_db', 'cache'))
        for root in map(Path, roots):
            if self.cache.is_relative_to(root.resolve()) or root.resolve().is_relative_to(self.cache):
                raise ValueError('Keep the protein evidence cache separate from stage directories')
        pins = {k: data[k] for k in ('swissprot_sha256', 'omamer_sha256')}
        if any(not isinstance(v, str) or not re.fullmatch('[0-9a-f]{64}', v) for v in pins.values()):
            raise ValueError('Both protein database SHA256 pins are required')
        if database_pins(self.prefix, self.metadata, self.db, self.proof) != pins:
            raise ValueError('Protein database SHA256 mismatch')
        tools = {name: tool_identity(name, self.proof) for name in ('mmseqs', 'omamer')}
        files = self.proof.read([Path(__file__), Path(swiss.__file__)])
        self.contract = dict(schema=1, search_scope=self.search_scope, databases=pins, tools=tools,
                             swissprot=STRONG, ordinary=swiss.DEFAULTS,
                             min_identity_pct=MIN_IDENTITY_PCT, omamer=OMA,
                             implementation={Path(k).name: v for k, v in files.items()})
        # Refuse mixed releases even across separate species commands.
        lock = self.cache / 'databases.json'
        atomic_json(lock, pins, immutable=True)
        self.proof.read([lock])
        if json.loads(lock.read_text()) != pins:
            raise ValueError('Mixed protein database releases')
        self.counts = Counter(batch_unique=0, swissprot_searched=0, omamer_searched=0)
        self.check()

    def check(self):
        if database_pins(self.prefix, self.metadata, self.db, self.proof) != self.contract['databases']:
            raise ValueError('Protein database inventory changed')
        self.proof.check()

    def _omamer(self, queries):
        key = swiss.encoded_hash([self.contract['databases']['omamer_sha256'], self.contract['tools']['omamer'],
                                  self.contract['omamer'], self.contract['implementation']])
        directory = self.cache / 'omamer' / key
        directory.mkdir(exist_ok=True, parents=True)
        result = {}
        with swiss.exclusive_lock(directory / 'cache.lock'), closing(
                sqlite3.connect(directory / 'hits.sqlite3', timeout=60)) as conn, conn:
            conn.execute('CREATE TABLE IF NOT EXISTS hits (query TEXT PRIMARY KEY, payload TEXT, checksum TEXT)')
            conn.execute('PRAGMA temp_store=MEMORY')
            conn.execute('CREATE TEMP TABLE wanted (query TEXT PRIMARY KEY)')
            conn.executemany('INSERT INTO wanted VALUES (?)', ((q,) for q in queries))
            for q, payload, checksum in conn.execute(
                    'SELECT h.* FROM wanted w CROSS JOIN hits h ON h.query=w.query'):
                if swiss.encoded_hash([key, q, payload]) == checksum:
                    result[q] = json.loads(payload)
            missing = {q: p for q, p in queries.items() if q not in result}
            if missing:
                conn.commit()
                with tempfile.TemporaryDirectory(prefix='gg-omamer-') as tmp:
                    fasta, out = Path(tmp) / 'query.fa', Path(tmp) / 'hits.tsv'
                    fasta.write_text(''.join(f'>{q}\n{p}\n' for q, p in sorted(missing.items())))
                    subprocess.run(['omamer', 'search', '--db', self.db, '--query', fasta, '--out', out,
                                    '--nthreads', str(self.cpus)], check=True)
                    fresh = read_omamer(out, missing)
                self.check()
                for q, value in fresh.items():
                    payload = json.dumps(value, sort_keys=True)
                    conn.execute('INSERT OR REPLACE INTO hits VALUES (?,?,?)',
                                 (q, payload, swiss.encoded_hash([key, q, payload])))
                result.update(fresh)
            self.counts['omamer_searched'] += len(missing)
        return result

    def search(self, proteins, *, swiss_only=False):
        """Deduplicate by amino acids, including identical translations from different codes."""
        normalized = {p: _normalize(p) for p in dict.fromkeys(proteins) if p}
        if not normalized:
            return {}
        queries, results = {}, {}
        for p in set(normalized.values()):
            # OMAmer 2.1 omits these queries. Never infer a negative result
            # from a missing row, or relax the separate genomic CDS gate.
            if len(p) < OMA['min_length']:
                results[p] = _unassessed(p)
            else:
                queries[sequence_key(p)] = p
        self.check()
        self.counts.update(batch_unique=len(queries) + len(results))
        if queries:
            hits, _, fresh = swiss.search(queries, self.prefix, self.metadata, self.cache / 'swissprot',
                                          swiss.DEFAULTS, self.contract['tools']['mmseqs']['version'],
                                          self.proof, self.cpus, self.memory, None, bind_queries=True)
            self.counts.update(swissprot_searched=fresh)
            hogs = None if swiss_only else self._omamer(queries)
            self.check()
            for q, p in queries.items():
                results[p] = dict(protein_sha256=q, length=len(p), swissprot=swiss_support(hits[q]),
                                  omamer=_unassessed_hog() if swiss_only else hogs[q])
        return {original: results[p] for original, p in normalized.items()}

    def rescue_decisions(self, accepted, code):
        paths = [path for primary in accepted for path in (primary, *primary.get('alternative_coding_paths', ()))]
        proteins = {p['model_id']: swiss.protein(p['sequence'], code) for p in paths}
        if len(proteins) != len(paths) or any(p.get('problems') for p in paths):
            raise ValueError('Expected unique previously admitted coding paths')
        options = {'swiss_only': True} if _decision_only(self) else {}
        evidence = self.search(proteins.values(), **options)
        rows = []
        for path in paths:
            identifier = path['model_id']
            item = evidence[proteins[identifier]] if proteins[identifier] else None
            reason = ('context_dependent_code' if item is None else
                      'too_short' if item['omamer'].get('reason') == 'too_short' else
                      TE_REASON if item['swissprot']['strong'] == 'te_only' else 'retain_prior_admission')
            rows.append(dict(model_id=identifier, cds_sha256=sequence_key(path['sequence']), genetic_code=code,
                             evidence=item, reason=reason, withhold=reason == TE_REASON))
        return rows


def architecture(fusion, parts):
    """Compare actual competing sequences. A family assignment never supplies a donor."""
    if any(p and p['omamer'].get('reason') == NOT_SEARCHED for p in [fusion, *parts]):
        return dict(fusion=fusion, products=parts, distinct_intact_hogs=None, separate_swissprot=None,
                    intact_fusion_hog=None, strong_fusion_hit=None, conflicts=[], reason=NOT_SEARCHED)
    split = all(parts) and len(parts) >= 2
    families = [p['omamer']['root'] for p in parts if p and p['omamer']['intact']]
    distinct = split and len(set(families)) == len(parts)
    accessions = [p['swissprot']['strong_accessions'] for p in parts
                  if p and p['swissprot']['strong'] == 'other_only']
    separate = (split and len(accessions) == len(parts)
                and sum(map(len, accessions)) == len(set().union(*accessions)))
    intact_hog = bool(fusion and fusion['omamer']['intact'])
    intact_hit = bool(fusion and fusion['swissprot']['strong_accessions'])
    conflicts = []
    if any(p and (p['swissprot']['group'] in ('te_only', 'both') or p['swissprot']['partial_te_homology'])
           for p in [fusion, *parts]):
        conflicts.append('te_support')
    if (intact_hit or intact_hog) and (distinct or separate):
        conflicts.append('support_for_both_architectures')
    if separate and len(families) > len(set(families)):
        conflicts.append('shared_root_hog')
    if distinct and len(accessions) == len(parts) and not separate:
        conflicts.append('shared_swissprot_accession')
    reason = ('missing_translation' if not fusion or not split else
              'too_short' if any(p['omamer'].get('reason') == 'too_short' for p in [fusion, *parts]) else
              'intact_fusion_support' if intact_hit or intact_hog else
              conflicts[0] if conflicts else
              'missing_distinct_intact_hogs' if not distinct else
              'missing_separate_swissprot_support' if not separate else 'concordant_split')
    return dict(fusion=fusion, products=parts, distinct_intact_hogs=distinct, separate_swissprot=separate,
                intact_fusion_hog=intact_hog, strong_fusion_hit=intact_hit, conflicts=conflicts, reason=reason)


def assess_architectures(evidence, alternatives, *, audit_only=()):
    """Batch deciding sequences once and reuse them even on audit-only alternatives."""
    omitted = set(audit_only) if _decision_only(evidence) else set()
    wanted, extra = set(), set()
    for key, (fusion, parts) in alternatives.items():
        batch = extra if key in omitted else wanted
        batch.update(p for p in (fusion, *parts) if p)
    # Validate even the sequences that won't be submitted, before running either tool.
    unrequested = {p: _normalize(p) for p in extra - wanted}
    if unrequested and not wanted and hasattr(evidence, 'check'):
        evidence.check()
    results = evidence.search(wanted) if wanted else {}
    if unrequested:
        # A skipped comparison can share some or all of its sequences with a
        # deciding proposal. Only mark sequences outside this batch's union.
        available = {p.removesuffix('*'): results[p] for p in wanted}
        for protein, sequence in unrequested.items():
            results[protein] = available[sequence] if sequence in available else _unassessed(sequence)

    def lookup(protein):
        return results[protein] if protein else None

    return {key: architecture(lookup(fusion), [lookup(p) for p in parts])
            for key, (fusion, parts) in alternatives.items()}


def boundary_decision(record, audit, votes, groups):
    """Count only complete reciprocal pairs. Missing evidence elsewhere cannot supply or cancel a vote."""
    minimum = record['minimum_species']
    members = [name for group in groups for name in group]
    checked, excluded = audit['checked_pairs'], audit['excluded_donors']
    fallback = record['fallback']
    if (record['reason'] not in ('insufficient_collinear_donor_species', 'split_support_on_one_sister_branch')
            or fallback['reason'] != 'missing_short_consecutive_pair'
            or record.get('fusion_annotation_support') or record.get('off_locus_fusion_donors')
            or record.get('ambiguous_donor_species') or set(excluded.values()) - ABSTENTIONS
            or votes.keys() != checked.keys() - excluded.keys()
            or any(p['relative_locus'] not in ('absent', 'inside', 'ambiguous') for p in checked.values())):
        reason = 'conflicting_panel_evidence'
    elif not all(checked[d]['relative_locus'] == 'absent' for d in votes):
        reason = 'not_missing_synteny'
    elif (not all(groups) or len(members) != len(set(members)) or set(members) != votes.keys()
          or len(groups) < 2 or len(votes) < max(2, minimum)):
        reason = 'insufficient_independent_reciprocal_pairs'
    elif record['protein_evidence']['reason'] != 'concordant_split':
        reason = record['protein_evidence']['reason']
    else:
        reason = 'supported_split'
    return dict(route=SPLIT_BASIS, reason=reason, minimum_species=minimum, support_groups=groups,
                minimum_groups=2, inside_species=[])


def freeze(config, root):
    """Bind the configuration and both databases before scheduling any worker."""
    path = Path(config).resolve(strict=True)
    evidence = ProteinEvidence(path, roots=[root])
    return dict(file=str(path), digest=evidence.proof.read([path])[str(path)], policy=evidence.contract)


def from_plan(spec, root, cpus, evidence=None):
    if spec is None:
        return evidence
    evidence = evidence or ProteinEvidence(spec['file'], cpus, roots=[root])
    if (evidence.contract != spec['policy'] or
            evidence.proof.read([spec['file']])[spec['file']] != spec['digest']):
        raise ValueError('Protein evidence changed since planning. Prepare a fresh plan.')
    evidence.check()
    return evidence


def reassess(rows, withheld, species, nearest, params, short_audit):
    """Re-evaluate only affected groups, including duplicate support for each path."""
    if __package__:
        from . import rescue_admission_replay as replay
        from . import rescue_gene_models as rescue
    else:
        import rescue_admission_replay as replay
        import rescue_gene_models as rescue
    retained = {rescue.coding_shape(row): row["retained_coding_path"] for row in rows
                if row.get("retained_coding_path")}
    for row in rows:
        identifier = row["model_id"]
        placement = row.get("placement_evidence")
        replay.reset_admission(row)
        if withheld is not None and placement is not None:
            row["placement_evidence"] = placement
        if withheld and identifier in withheld:
            row["problems"].append(withheld[identifier])
    rescue.consolidate(rows, [], species, nearest, retained_paths=retained, params=params, short_audit=short_audit)


def record_decisions(decisions, accepted):
    final = {path["model_id"] for primary in accepted
             for path in (primary, *primary.get("alternative_coding_paths", ()))}
    if not final <= {row["model_id"] for row in decisions if not row["withhold"]}:
        raise ValueError("Protein reclassification cannot add or restore withheld paths")
    for row in decisions:
        row["admitted"] = row["model_id"] in final
        if not row["admitted"] and not row["withhold"]:
            row["reason"] = "withheld_on_path_reassessment"


def filter_models(evidence, models, code, species, nearest, params, short_audit, directory):
    """Same decisions as compact replay, before the first store/QC publication."""
    admitted = [m for m in models if m["status"] == "accepted"]
    decisions = evidence.rescue_decisions(admitted, code)
    withheld = {row["model_id"]: row["reason"] for row in decisions if row["withhold"]}
    if withheld:
        affected = set()
        for primary in admitted:
            group = {p['model_id'] for p in (primary, *primary.get('alternative_coding_paths', ()))}
            if not group.isdisjoint(withheld):
                affected.update(group)
        rows = [m for m in models if m.get("model_id") in affected and
                m["status"] in {"accepted", "duplicate_support", "accepted_alternative_path"}]
        if {r["model_id"] for r in rows} != affected:
            raise ValueError("Missing admitted candidate during protein reassessment")
        reassess(rows, withheld, species, nearest, params, short_audit)
        admitted = (m for m in models if m["status"] == "accepted")
    record_decisions(decisions, admitted)
    atomic_json(directory / 'protein_evidence.json', dict(species=species, policy=evidence.contract, paths=decisions))


def replay_rescue(previous, output, evidence):
    """Filter the verified accepted stream and republish the ordinary augmented view."""
    import rescue_admission_replay as replay
    import rescue_gene_models as rescue

    previous, root = Path(previous).resolve(strict=True), Path(output).resolve()
    if (root / 'plan.json').is_file():
        plan = rescue.load(root)
        cache = plan['request'].get('admission_cache') or {}
        rescue.require_same_key(str(previous), cache.get('root'))
        rescue.require_same_key('protein_evidence', cache.get('contract', {}).get('scope'))
        rescue.require_same_key(evidence.contract, cache['contract']['policy'])
    else:
        plan = replay.build_plan(previous, None, root, protein_evidence=evidence)
    replay.prepare(root, plan, evidence.cpus)
    for name in plan['species']:
        rescue.rescue(root, plan, name, evidence.cpus, protein_evidence=evidence)
    evidence.check()
    result = rescue.finalize(root, plan, hash_workers=evidence.cpus)
    evidence.check()
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    pin = commands.add_parser('pin', help='Print the database pins for a trusted local release')
    for field in ('swissprot-prefix', 'swissprot-metadata', 'omamer-db', 'cache'):
        pin.add_argument('--' + field, type=Path, required=True)
    pin.add_argument('--output', type=Path, help='Write an immutable configuration and print its path')
    pin.add_argument('--memory-gb', type=int, default=8)
    pin.add_argument('--search-scope', choices=SEARCH_SCOPES, default='decision',
                     help='Search for adoption decisions only (default) or include full audit comparisons')
    replay = commands.add_parser('rescue', help='Apply the policy to a completed compact rescue')
    replay.add_argument('--previous-output', type=Path, required=True)
    replay.add_argument('--output', type=Path, required=True)
    replay.add_argument('--protein-evidence', type=Path, required=True)
    replay.add_argument('--cpus', type=int, default=1)
    args = parser.parse_args()
    if args.command == 'pin':
        config = {k: str(v.resolve()) if isinstance(v, Path) else v for k, v in vars(args).items() if k not in {'command', 'output'}}
        if args.output and args.output.exists():
            existing = json.loads(args.output.read_bytes())
            if any(existing.get(k) != v for k, v in config.items()):
                raise ValueError('Different database paths or settings. Use a new protein evidence configuration.')
            print(args.output.resolve())
            return
        config.update(database_pins(args.swissprot_prefix.resolve(), args.swissprot_metadata.resolve(),
                                    args.omamer_db.resolve(), FreshDigestBatch()))
        if args.output:
            atomic_json(args.output, config, immutable=True)
            print(args.output.resolve())
        else:
            print(json.dumps(config, sort_keys=True, indent=2))
    else:
        evidence = ProteinEvidence(args.protein_evidence, args.cpus, roots=(args.previous_output, args.output))
        augmented = replay_rescue(args.previous_output, args.output, evidence)
        print(json.dumps(dict(augmented=str(augmented), counts=evidence.counts)))


if __name__ == '__main__':
    main()
