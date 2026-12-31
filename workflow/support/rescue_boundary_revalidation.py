"""Recheck nearby coding boundaries using source DNA and complete donor alignments.

This is a second prediction step, not a relaxation of the strict CDS validator.
Original predictor records and failed or ambiguous alternatives remain auditable.
"""
from __future__ import annotations

import hashlib
import itertools
import math
from functools import lru_cache
from operator import eq

from Bio.Align import PairwiseAligner
from Bio.Data import CodonTable
from Bio.Seq import Seq

try:
    from gene_model_species_profiles import DEFAULT_MIN_INTRON
    from rescue_homology_policy import homology_supported
    from rescue_raw_validation import copy_validation_data
except ImportError:
    from .gene_model_species_profiles import DEFAULT_MIN_INTRON
    from .rescue_homology_policy import homology_supported
    from .rescue_raw_validation import copy_validation_data

_CANONICAL = {("GT", "AG"), ("GC", "AG"), ("AT", "AC")}
_REVERSE_CANONICAL = {(str(Seq(donor).reverse_complement()), str(Seq(acceptor).reverse_complement()))
                      for donor, acceptor in _CANONICAL}
_RECHECKABLE = {"missing_start", "missing_stop", "noncanonical_splice", "short_coding_intron"}
_AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWY")
_SPLICE_RADIUS = 30
_PATH_BUDGET = 128


def _sha(sequence):
    return hashlib.sha256(sequence.encode("ascii")).hexdigest()


def _dna(model, genome):
    pieces = [genome.fetch(model["seqid"], a, b).upper() for a, b, _ in model["cds"]]
    if model["strand"] == "-":
        pieces = [str(Seq(piece).reverse_complement()) for piece in pieces]
    return "".join(pieces)


def _phases(blocks):
    result, cumulative = [], 0
    for a, b, _ in blocks:
        result.append([a, b, (3 - cumulative % 3) % 3])
        cumulative += b - a
    return result


def _junction(model, previous, following, genome):
    a, b = (previous[1], following[0]) if model["strand"] == "+" else (following[1], previous[0])
    if a < 0 or b > genome.get_reference_length(model["seqid"]) or b - a < 4:
        return None
    donor = genome.fetch(model["seqid"], a, a + 2).upper()
    acceptor = genome.fetch(model["seqid"], b - 2, b).upper()
    if model["strand"] == "-":
        donor, acceptor = str(Seq(acceptor).reverse_complement()), str(Seq(donor).reverse_complement())
    return donor, acceptor


def _splice_end_options(genome, seqid, exon, field, length):
    """Read all dinucleotides at one adjustable exon boundary in one fetch."""
    boundary = exon[field]
    if field == 1:
        if exon[0] < 0:
            return []
        first = max(boundary - _SPLICE_RADIUS, exon[0] + 1)
        last = min(boundary + _SPLICE_RADIUS, length - 2)
        shift = 0
    else:
        if exon[1] > length:
            return []
        first = max(boundary - _SPLICE_RADIUS, 2)
        last = min(boundary + _SPLICE_RADIUS, exon[1] - 1)
        shift = -2
    if first > last:
        return []
    dna = genome.fetch(seqid, first + shift, last + shift + 2).upper()
    return [(position - boundary, position, dna[i:i + 2])
            for i, position in enumerate(range(first, last + 1))]


def _splice_choices(model, genome, maximum_intron, minimum_intron=DEFAULT_MIN_INTRON):
    choices = []
    forward = model["strand"] == "+"
    previous_field, following_field = (1, 0) if forward else (0, 1)
    canonical = _CANONICAL if forward else _REVERSE_CANONICAL
    direction = 1 if forward else -1
    seqid = model["seqid"]
    length = None
    for previous, following in zip(model["cds"], model["cds"][1:], strict=False):
        a, b = (previous[1], following[0]) if forward else (following[1], previous[0])
        short = 4 <= b - a < minimum_intron
        if not short and _junction(model, previous, following, genome) in _CANONICAL:
            choices.append([(0, 0)])
            continue
        if length is None:
            length = genome.get_reference_length(seqid)
        donors = _splice_end_options(genome, seqid, previous, previous_field, length)
        acceptors = _splice_end_options(genome, seqid, following, following_field, length)
        found = [(x, y) for x, p, donor in donors for y, c, acceptor in acceptors
                 if (donor, acceptor) in canonical and minimum_intron <= direction * (c - p) <= maximum_intron]
        if short:
            found.insert(0, None)  # Evaluate a continuous coding block with the same donor checks.
        if not found:
            return [], "no_nearby_canonical_splice"
        choices.append(found)
        if math.prod(map(len, choices)) > _PATH_BUDGET:
            return [], "splice_candidate_budget_exceeded"
    return choices, None


def _starts(model, genome, maximum, allowed, needed):
    if not needed:
        return [model["cds"]]
    first = model["cds"][0]
    start, end = first[:2]
    seqid = model["seqid"]
    forward = model["strand"] == "+"
    length = genome.get_reference_length(seqid)
    minimum = -min(_SPLICE_RADIUS, end - start - 1)
    maximum = min(maximum, start if forward else length - end)
    if forward:
        dna = genome.fetch(seqid, start - maximum, min(end, start - minimum + 3)).upper()
    else:
        dna = genome.fetch(seqid, max(start, end + minimum - 3), end + maximum).upper()
        dna = str(Seq(dna).reverse_complement())
    result = []
    tail = None
    # A prediction boundary may be off by one base. Examine all positions,
    # then require a complete, frame-consistent CDS and a full donor alignment.
    for offset in range(minimum, maximum + 1):
        index = maximum - offset
        codon = dna[index:index + 3]
        if len(codon) < 3:
            # A start codon can span a short first exon and the next exon(s).
            if tail is None:
                tail = ""
                for exon_start, exon_end, _ in model["cds"][1:]:
                    extent = min(2 - len(tail), exon_end - exon_start)
                    piece = (genome.fetch(seqid, exon_start, exon_start + extent) if forward
                             else str(Seq(genome.fetch(seqid, exon_end - extent, exon_end)).reverse_complement()))
                    tail += piece.upper()
                    if len(tail) == 2:
                        break
            codon += tail[:3 - len(codon)]
        if codon in allowed:
            blocks = copy_validation_data(model["cds"])
            blocks[0][0 if forward else 1] += -offset if forward else offset
            result.append(blocks)
    return result


def _stop(model, genome, maximum, stop_codons):
    sequence = _dna(model, genome)
    if len(sequence) % 3 == 0 and sequence[-3:] in stop_codons:
        return model
    blocks = copy_validation_data(model["cds"])
    last = blocks[-1]
    length = genome.get_reference_length(model["seqid"])
    room = length - last[1] if model["strand"] == "+" else last[0]
    extent = min(maximum, room)
    downstream = (genome.fetch(model["seqid"], last[1], last[1] + extent) if model["strand"] == "+"
                  else str(Seq(genome.fetch(model["seqid"], last[0] - extent, last[0])).reverse_complement())).upper()
    dna = sequence + downstream
    # The first genomic in-frame stop is the only contiguous terminal choice.
    for end in range(len(sequence) + 1, len(dna) + 1):
        if end % 3 == 0 and dna[end - 3:end] in stop_codons:
            if model["strand"] == "+":
                last[1] += end - len(sequence)
            else:
                last[0] -= end - len(sequence)
            return {**model, "cds": _phases(blocks)}
    return None


@lru_cache(maxsize=512)
def _tracebacks(protein, donor, limit):
    """Keep only immutable per-traceback counts, without retaining alignment matrices."""
    aligner = PairwiseAligner(mode="global", match_score=2, mismatch_score=-1,
                              open_gap_score=-5, extend_gap_score=-.5)
    alignments = aligner.align(protein, donor)
    counts = []
    # Optimal paths may be combinatorial. Only ask for one extra traceback.
    for alignment in itertools.islice(alignments, limit + 1):
        if len(counts) == limit:
            return tuple(counts), True
        xs, ys = alignment.coordinates.tolist()
        aligned = matches = begin = end = 0
        first = last = -1
        for i in range(1, len(xs)):
            a, b, c, d = xs[i - 1], xs[i], ys[i - 1], ys[i]
            if a == b or c == d:
                continue
            if not aligned:
                first, begin = a, c
            aligned += b - a
            matches += sum(map(eq, protein[a:b], donor[c:d]))
            last, end = b - 1, d
        counts.append((matches, aligned, begin, end, first, last))
    return tuple(counts), False


def _alignment(protein, donor, params, overhang):
    if len(protein) * len(donor) > params.get("terminal_max_alignment_cells", 25_000_000):
        return None, "alignment_cell_budget_exceeded"
    limit = params.get("terminal_max_optimal_alignments", 8)
    if type(limit) is not int or not 0 < limit <= 32:
        raise ValueError("Invalid donor alignment traceback budget")
    trace = _tracebacks if len(protein) + len(donor) <= 4096 else _tracebacks.__wrapped__
    paths, truncated = trace(protein, donor, limit)
    evidence = []
    for matches, aligned, begin, end, first, last in paths:
        identity = matches / max(1, aligned)
        coverage, recipient = aligned / len(donor), aligned / len(protein)
        terminal = first == begin == 0 and end == len(donor) and last >= len(protein) - 1 - overhang
        evidence.append({"coverage": coverage, "identity": identity, "recipient_coverage": recipient,
                         "score": identity * min(coverage, recipient), "donor_termini_supported": terminal,
                         "query_start": begin, "query_end": end})
    valid = [e for e in evidence if e["donor_termini_supported"]
             and homology_supported(min(e["coverage"], e["recipient_coverage"]), e["identity"], params)]
    if not valid:
        return {"optimal_alignments": evidence}, ("donor_alignment_budget_exceeded" if truncated
                                                  else "no_complete_donor_alignment")
    best = max(valid, key=lambda e: e["score"])
    best["optimal_alignments_reviewed"] = len(evidence)
    best["optimal_alignments_truncated"] = truncated
    # Multiple tracebacks for one identical genomic CDS do not create multiple
    # genomic paths. Distinct CDS coordinates are compared separately below.
    return best, "donor_alignment_budget_exceeded" if truncated else None


def revalidate_boundaries(model, genome, genetic_code, params, donor_protein, validate_model, *, copy_model=None):
    problems = set(model.get("problems", ()))
    if not problems & _RECHECKABLE or problems - _RECHECKABLE:
        return model
    if model.get("frameshift") or not homology_supported(model["coverage"], model["identity"], params):
        return model
    copier = copy_validation_data if copy_model is None else copy_model
    result = copier(model)
    maximum = params.get("terminal_max_extension", 300)
    overhang = params.get("terminal_max_unaligned_c_overhang", 2)
    margin = params.get("terminal_minimum_margin", .02)
    if type(maximum) is not int or maximum < 1 or type(overhang) is not int or not 0 <= overhang <= 2:
        raise ValueError("Invalid coding-boundary search limits")
    if type(margin) not in (int, float) or not math.isfinite(margin) or not 0 <= margin <= 1:
        raise ValueError("Invalid coding-boundary score margin")
    donor = str(donor_protein or "").upper().removesuffix("*")
    audit = {"schema": 1, "status": "proposal", "splice_radius_nt": _SPLICE_RADIUS,
             "maximum_candidate_paths": _PATH_BUDGET, "original_cds": copy_validation_data(model["cds"]),
             "original_sequence_sha256": _sha(model.get("sequence", "")), "original_problems": sorted(problems),
             "original_alignment": {k: model.get(k) for k in ("coverage", "identity", "query_start", "query_end", "query_length", "paf")},
             "attempts": [], "reasons": []}
    result["boundary_revalidation"] = audit

    def reject(reason):
        audit.update(status="rejected", reasons=[reason])
        return result

    if not donor or set(donor) - _AMINO_ACIDS:
        return reject("missing_or_ambiguous_donor_protein")
    if _dna(model, genome) != model.get("sequence"):
        return reject("source_sequence_mismatch")
    baseline = validate_model(copier(model), genome, genetic_code, params)
    if baseline["cds"] != model["cds"] or baseline["sequence"] != model["sequence"] or set(baseline["problems"]) != problems:
        return reject("input_not_already_strictly_checked")
    choices, error = _splice_choices(model, genome, params.get("max_intron", math.inf),
                                     params.get("min_intron", DEFAULT_MIN_INTRON))
    if error:
        return reject(error)
    codons = CodonTable.unambiguous_dna_by_id[genetic_code]
    candidates, examined = {}, set()
    audit["genomic_rejection_counts"], audit["genomic_rejection_samples"] = {}, []
    left_field, right_field = (1, 0) if model["strand"] == "+" else (0, 1)
    for shifts in itertools.product(*choices):
        blocks = copy_validation_data(model["cds"])
        for i, shift in enumerate(shifts):
            if shift is not None:
                x, y = shift
                blocks[i][left_field] += x
                blocks[i + 1][right_field] += y
        # Adjacent junction proposals can otherwise invert a short middle
        # exon even though each junction was valid in isolation.
        if any(not 0 <= a < b <= genome.get_reference_length(model["seqid"]) for a, b, _ in blocks):
            continue
        merged = [blocks[0]]
        for i, block in enumerate(blocks[1:]):
            if shifts[i] is None:
                merged[-1][left_field] = block[left_field]
            else:
                merged.append(block)
        proposed = {**model, "cds": _phases(merged)}
        for start_blocks in _starts(proposed, genome, maximum, codons.start_codons, "missing_start" in problems):
            proposed = {**model, "cds": _phases(start_blocks)}
            c_bound = min(maximum, 3 * (overhang + 1)) if model.get("query_end") == len(donor) else maximum
            stopped = _stop(proposed, genome, c_bound, codons.stop_codons)
            if stopped is None:
                continue
            key = tuple(tuple(b) for b in stopped["cds"])
            if key in examined:
                continue
            examined.add(key)
            audit["examined_genomic_paths"] = len(examined)
            if len(examined) > _PATH_BUDGET * 32:
                return reject("examined_genomic_path_budget_exceeded")
            checked = validate_model(copier(stopped), genome, genetic_code, params)
            if checked["problems"]:
                for problem in checked["problems"]:
                    counts = audit["genomic_rejection_counts"]
                    counts[problem] = counts.get(problem, 0) + 1
                if len(audit["genomic_rejection_samples"]) < 16:
                    audit["genomic_rejection_samples"].append({"cds": checked["cds"], "problems": checked["problems"]})
                continue
            candidates[key] = checked
            if len(candidates) > _PATH_BUDGET:
                return reject("strict_genomic_candidate_budget_exceeded")
    if not candidates:
        return reject("no_complete_genomic_boundary_path_within_bounds")
    valid, uncertain = [], []
    for candidate in candidates.values():
        checked = validate_model(copier(candidate), genome, genetic_code, params)
        attempt = {"cds": copy_validation_data(checked["cds"]), "problems": checked["problems"]}
        audit["attempts"].append(attempt)
        if checked["problems"]:
            continue
        protein = str(Seq(checked["sequence"]).translate(table=genetic_code)).removesuffix("*")
        if checked["sequence"][:3] in codons.start_codons and donor.startswith("M"):
            protein = "M" + protein[1:]
        alignment, error = _alignment(protein, donor, params, overhang)
        attempt.update(alignment=alignment, sequence_sha256=_sha(checked["sequence"]))
        if error:
            attempt["reasons"] = [error]
            if error in {"alignment_cell_budget_exceeded", "donor_alignment_budget_exceeded"}:
                uncertain.append(attempt)
            if not alignment or not alignment.get("donor_termini_supported"):
                continue
        checked.update(coverage=alignment["coverage"], identity=alignment["identity"],
                       query_start=alignment["query_start"], query_end=alignment["query_end"],
                       query_length=len(donor), query_span_coverage=(alignment["query_end"] - alignment["query_start"]) / len(donor),
                       alignment_source="boundary_revalidation_global")
        valid.append((alignment["score"], checked, attempt))
    audit["supports_intact_homolog"] = bool(valid)
    audit["intact_donor_supported_paths"] = [
        {"cds": checked["cds"], "sequence_sha256": attempt["sequence_sha256"],
         "coverage": checked["coverage"], "identity": checked["identity"],
         "recipient_coverage": attempt["alignment"]["recipient_coverage"]}
        for _, checked, attempt in valid]
    audit["orthology"], audit["expected_copy"] = "unassigned", "unassigned"
    if uncertain:
        audit.update(status="ambiguous", reasons=["unresolved_donor_alignment_budget"])
        return result
    if not valid:
        return reject("no_strict_donor_supported_boundary_path")
    valid.sort(key=lambda row: row[0], reverse=True)
    if len(valid) > 1 and valid[0][0] - valid[1][0] <= margin:
        audit.update(status="ambiguous", reasons=["alternative_genomic_boundary_paths_within_score_margin"])
        return result
    _, selected, attempt = valid[0]
    selected = validate_model(selected, genome, genetic_code, params)
    if selected["problems"]:
        return reject("selected_boundary_path_failed_final_validation")
    audit.update(status="completed", selected_cds=attempt["cds"],
                 selected_sequence_sha256=attempt["sequence_sha256"],
                 score_margin=valid[0][0] - valid[1][0] if len(valid) > 1 else None)
    selected["boundary_revalidation"] = audit
    selected["partial_evidence"] = {"partial": False, "completed_from_partial": bool(problems & {"missing_start", "missing_stop"}),
                                    "original_missing_termini": sorted(problems & {"missing_start", "missing_stop"})}
    return selected


def validated_boundary_candidates(model, genome, genetic_code, params, donor_protein, validate_model):
    """Expose complete competing boundary paths to the final locus selection.

    The failed source prediction remains in the audit. Only a fully examined
    boundary search with a path-score tie qualifies. Recheck source DNA and
    donor alignment for every emitted path; a saved presence flag alone never
    admits a model, and an exhausted search budget still abstains.
    """
    audit = model.get('boundary_revalidation', {})
    if (model.get('boundary_candidate') or audit.get('status') != 'ambiguous'
            or audit.get('reasons') != ['alternative_genomic_boundary_paths_within_score_margin']
            or set(model.get('problems', ())) - _RECHECKABLE - {'unanchored_genome_search', 'outside_expected_synteny_interval'}):
        return []
    donor = str(donor_protein or '').upper().removesuffix('*')
    if not donor or set(donor) - _AMINO_ACIDS:
        return []
    result = []
    for attempt in audit.get('attempts', ()):
        alignment = attempt.get('alignment') or {}
        if (attempt.get('problems') or attempt.get('reasons') or not alignment.get('donor_termini_supported')
                or alignment.get('optimal_alignments_truncated') is not False):
            continue
        candidate = copy_validation_data(model)
        candidate.update(cds=copy_validation_data(attempt['cds']), coverage=alignment['coverage'], identity=alignment['identity'])
        checked = validate_model(candidate, genome, genetic_code, params)
        if checked['problems'] or _sha(checked['sequence']) != attempt.get('sequence_sha256'):
            continue
        protein = str(Seq(checked['sequence']).translate(table=genetic_code)).removesuffix('*')
        codons = CodonTable.unambiguous_dna_by_id[genetic_code]
        if checked['sequence'][:3] in codons.start_codons and donor.startswith('M'):
            protein = 'M' + protein[1:]
        fresh, error = _alignment(protein, donor, params, params.get('terminal_max_unaligned_c_overhang', 2))
        if error:
            continue
        checked.update(coverage=fresh['coverage'], identity=fresh['identity'],
                       query_start=fresh['query_start'], query_end=fresh['query_end'], query_length=len(donor),
                       query_span_coverage=(fresh['query_end'] - fresh['query_start']) / len(donor),
                       alignment_source='boundary_revalidation_global',
                       boundary_candidate={'basis': 'strict_genomic_cds_and_complete_donor_alignment',
                                           'source_cds': copy_validation_data(model['cds']),
                                           'representative_status': 'ambiguous'},
                       partial_evidence={'partial': False, 'completed_from_partial': bool(set(model['problems']) & {'missing_start', 'missing_stop'}),
                                         'original_missing_termini': sorted(set(model['problems']) & {'missing_start', 'missing_stop'})})
        checked['evidence'] = {**checked.get('evidence', {}), 'boundary_candidate': checked['boundary_candidate']}
        result.append(checked)
    return result
