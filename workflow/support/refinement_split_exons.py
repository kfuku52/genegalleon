"""Measure terminal CDS exon conservation for one withheld native split.

The inputs are caller-verified chains, independent of the saved decision and
donor eligibility. See docs/protein-evidence.md for a one-pair replay.
"""

import re
from itertools import pairwise

from Bio.Align import PairwiseAligner
from Bio.Data import CodonTable

__all__ = ['score_split_exons']

_ENDS = (('first', 'C'), ('second', 'N'))
_MAX_MATCH_ALIGNMENTS = 8
_MAX_DIAGNOSTIC_ALIGNMENTS = 2048
_MAX_TRACEBACK_RESIDUES = 4_000_000


class _Invalid(ValueError):
    """Reason why a comparison cannot establish a strict match."""


def _require(condition, reason):
    if not condition:
        raise _Invalid(reason)


def _valid_id(value):
    return isinstance(value, str) and value not in ('', '.') and not any(c.isspace() for c in value)


def _integers(row, size):
    return isinstance(row, (tuple, list)) and len(row) == size and all(type(x) is int for x in row)


def _oriented(block, strand):
    a, b, _ = block
    return (a, b) if strand == '+' else (-b, -a)


def _validate_chain(model, target_code=None):
    """Require a complete coding chain. Phase counts bases to the next codon."""
    _require(isinstance(model, dict), 'invalid_model')
    strand, blocks, protein = model['strand'], model['cds'], model['protein']
    _require(_valid_id(model['seqid']) and strand in ('+', '-'), 'invalid_reference_or_strand')
    _require(isinstance(blocks, (list, tuple)) and blocks, 'missing_cds')
    code = model.get('genetic_code', 1 if target_code is None else target_code)
    _require(type(code) is int and code in CodonTable.unambiguous_dna_by_id, 'invalid_genetic_code')
    _require(target_code is None or code == target_code, 'inconsistent_target_code')
    # Catalog translation uses the ordinary amino acid of the initiation
    # codon. Its exact DNA (e.g. TTG vs TTA for L) is verified by the caller.
    table = CodonTable.unambiguous_dna_by_id[code]
    _require(isinstance(protein, str) and re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+', protein)
            and protein[0] in {table.forward_table[c] for c in table.start_codons}, 'invalid_protein_or_start')
    previous, length = None, 0
    for block in blocks:
        _require(_integers(block, 3) and 0 <= block[0] < block[1], 'invalid_cds_interval')
        start, stop = _oriented(block, strand)
        _require(previous is None or previous < start, 'cds_order_or_overlap')
        # Donor and acceptor dinucleotides cannot share bases.
        _require(previous is None or start - previous >= 4, 'invalid_splice')
        _require(block[2] == -length % 3, 'invalid_cds_phase')
        previous = stop
        length += stop - start
    _require(length == 3 * (len(protein) + 1), 'cds_protein_length_mismatch')
    return code


def _check_source_flank(source, product, flank):
    """Map shared genomic bases to full source codons, including split codons."""
    strand = source['strand']
    bases, offset, anchored = {}, 0, False
    for block in source['cds']:
        a, b = _oriented(block, strand)
        pos = 0
        for other in product['cds']:
            c, d = _oriented(other, strand)
            left, right = max(a, c), min(b, d)
            if left < right:
                shift = pos - c - (offset - a)
                _require(shift % 3 == 0, 'out_of_frame_source_overlap')
                anchored |= block == flank
                for i in range(offset + left - a, offset + right - a):
                    bases[i] = i + shift
            pos += d - c
        offset += b - a
    mapped = False
    before, after = source['protein'] + '*', product['protein'] + '*'
    for i, j in bases.items():
        if i % 3 or bases.get(i + 1) != j + 1 or bases.get(i + 2) != j + 2:
            continue
        _require(before[i//3] == after[j//3], 'inconsistent_source_translation')
        mapped |= i//3 < len(source['protein'])
    _require(anchored and mapped, 'unmapped_source_flank')


def _validate_target(source, products, bridge):
    """Verify the original splice and check both products against its coding flanks."""
    code = _validate_chain(source)
    _require(isinstance(products, (tuple, list)) and len(products) == 2 and _integers(bridge, 2),
            'invalid_pair_or_splice')
    strand = source['strand']
    for product in products:
        _validate_chain(product, code)
        _require((product['seqid'], product['strand']) == (source['seqid'], strand), 'different_locus')
    left, right = products
    _require(_oriented(left['cds'][-1], strand)[1] <= _oriented(right['cds'][0], strand)[0],
            'overlapping_or_reversed_products')
    for a, b in pairwise(source['cds']):
        if tuple(bridge) == ((a[1], b[0]) if strand == '+' else (b[1], a[0])):
            _check_source_flank(source, left, a)
            _check_source_flank(source, right, b)
            return code
    raise _Invalid('not_original_splice')


def _junction(model, end):
    """Return the nucleotide offset and complete amino acid interval of the end exon."""
    blocks, length = model['cds'], len(model['protein'])
    _require(len(blocks) >= 2, 'no_terminal_junction')
    if end == 'C':
        a, b, phase = blocks[-1]
        offset = 3 * (length + 1) - (b - a)
        return offset, phase, min(length, (offset + 2) // 3), length
    a, b, _ = blocks[0]
    offset = b - a
    return offset, blocks[1][2], 0, offset // 3


def _unique(protein, start, stop):
    motif = protein[start:stop]
    return protein.find(motif) == protein.rfind(motif) and motif not in (motif + motif)[1:-1]


def _align(q, s, start, stop, row, diagnose_ambiguous):
    """Measure the novel interval independently of splice and identity tests.

    Report minima over the optimal alignments. Only residue pairs common to
    every optimum may anchor a cut or prove continuous terminal coverage.
    """
    _require(len(q) * len(s) <= 25_000_000, 'alignment_too_large')
    aligner = PairwiseAligner(mode='global', match_score=2, mismatch_score=-1,
                              open_gap_score=-5, extend_gap_score=-.5)
    alignments = aligner.align(q, s)
    limit = _MAX_MATCH_ALIGNMENTS
    if diagnose_ambiguous:
        # Counting paths can itself overflow. Ordinary calls only look for a ninth trace.
        try:
            limit = len(alignments)
        except (OverflowError, TypeError, ValueError, NotImplementedError) as error:
            raise _Invalid('ambiguous_alignment') from error
        if limit > _MAX_MATCH_ALIGNMENTS:
            _require(limit <= _MAX_DIAGNOSTIC_ALIGNMENTS, 'ambiguous_alignment')
            _require(limit * (len(q) + len(s)) <= _MAX_TRACEBACK_RESIDUES, 'ambiguous_alignment')

    common = None
    count = 0
    aligned = identical = stop - start
    coverage = identity = 1.0
    for count, alignment in enumerate(alignments, 1):
        _require(count <= limit, 'ambiguous_alignment')
        pairs = {i: int(c) + i - int(a) for (a, b), (c, _) in zip(*alignment.aligned, strict=True)
                 for i in range(int(a), int(b))}
        novel = [i for i in range(start, stop) if i in pairs]
        aligned = min(aligned, len(novel))
        identical = min(identical, sum(q[i] == s[pairs[i]] for i in novel))
        coverage = min(coverage, len(pairs) / max(len(q), len(s)))
        identity = min(identity, sum(q[i] == s[j] for i, j in pairs.items()) / max(1, len(pairs)))
        common = pairs if common is None else {i: j for i, j in common.items() if pairs.get(i) == j}
    _require(not diagnose_ambiguous or count == limit, 'ambiguous_alignment')
    _require(count, 'missing_alignment')
    row.update(alignments=count, aligned_residues=aligned, identical_residues=identical,
               coverage=coverage, identity=identity)
    return common


def _compare(product, donor, bridge, end, row, diagnose_ambiguous):
    terminal = product['cds'][-1 if end == 'C' else 0]
    row['exon'] = list(terminal)
    _require(bridge[0] < terminal[0] < terminal[1] < bridge[1], 'not_new_terminal_exon')
    offset, phase, start, stop = _junction(product, end)
    row.update(junction_nt=offset, phase=phase, novel_interval=[start, stop], novel_residues=stop-start)
    _require(donor is not None, 'missing_homolog')
    q, s = product['protein'], donor['protein']
    pairs = _align(q, s, start, stop, row, diagnose_ambiguous)
    ambiguous = row['alignments'] > _MAX_MATCH_ALIGNMENTS
    # A single-exon donor has no cut to measure. Keep the original ambiguity reason.
    if ambiguous and len(donor['cds']) == 1:
        raise _Invalid('ambiguous_alignment')
    other, other_phase, ds, de = _junction(donor, end)
    row.update(donor_junction_nt=other, donor_phase=other_phase, donor_interval=[ds, de],
               donor_exon=list(donor['cds'][-1 if end == 'C' else 0]))

    # Map the cut itself, independent of distance to the protein end. A
    # between-codon splice needs both neighbors. A split codon maps as one
    # residue, with the same within-codon cut, and never counts as novel.
    cut = offset // 3
    shift = other // 3 - cut
    anchors = (cut,) if phase else (cut - 1, cut)
    row['junction_conserved'] = phase == other_phase and all(pairs.get(i) == i + shift for i in anchors)
    lo, hi = cut - 3, (offset + 2) // 3 + 3
    # Both three-codon flanks must fit without crossing another splice.
    context = 0 <= lo and hi <= len(q) and 0 <= lo + shift and hi + shift <= len(s)
    for model in (product, donor):
        a, b, _ = model['cds'][-2 if end == 'C' else 1]
        context &= b - a >= 9 + (offset % 3 if end == 'C' else phase)
    if context and row['junction_conserved']:
        row.update(context_interval=[lo, hi],
                   ungapped_context=all(pairs.get(i) == i + shift for i in range(lo, hi)),
                   identical_context=sum(pairs.get(i) == i + shift and q[i] == s[i+shift] for i in range(lo, hi)))

    # The strict match still requires the full exon through the aligned end,
    # the existing terminal minimum and the conserved_split_bridge floors.
    _require(not ambiguous, 'ambiguous_alignment')
    _require(stop - start >= 6, 'short_novel_exon')
    _require(phase == other_phase, 'junction_phase_mismatch')
    _require(stop - start == de - ds, 'junction_position_mismatch')
    _require(context, 'short_junction_context')
    _require(row['ungapped_context'] and all(pairs.get(i) == i + shift for i in range(start, stop)),
            'gapped_or_displaced_terminal_context')
    _require(row['coverage'] >= .90 and row['identity'] >= .80, 'weak_alignment')
    _require(4 * row['identical_residues'] >= 3 * (stop-start), 'weak_exon_identity')
    _require(4 * row['identical_context'] >= 3 * (hi-lo), 'weak_junction_context')
    for protein, delta in ((q, 0), (s, shift)):
        _require(_unique(protein, lo+delta, hi+delta) and _unique(protein, start+delta, stop+delta),
                'repeated_context_or_exon')


def _empty(end, reason=None):
    return dict(end=end, matched=False, reason=reason, junction_conserved=False, ungapped_context=False,
                aligned_residues=0, identical_residues=0)


def score_split_exons(source, products, bridge, homologs, *, diagnose_ambiguous=False):
    """Pure, per-end comparison in transcription order, independent of voting.

    Pass three target models and two corresponding donor models (None for a
    missing homolog). Each has seqid, strand, cds=[[start,end,phase], ...] in
    genomic 0-based half-open coordinates including the stop, and a stop-free
    protein. genetic_code defaults to 1 for source and donors. Products use
    the source code. bridge=[low,high] is the removed genomic intron on either
    strand. The caller verifies the complete genomic translations including
    initiation codons. Return first (C) and second (N) independently.
    Each row reports matched and reason. Protein intervals are zero-based
    half-open. Only the complete residues of an exon strictly inside the
    bridge count, excluding the stop and any codon split at the junction.

    aligned_residues and identical_residues count paired and identical novel
    residues anywhere on the donor protein. They and the global coverage and
    identity are minima over optimal alignments. An absent alignments field
    means no reliable measurement (zero counts). junction_conserved requires
    the same phase and aligned cut across all optima. ungapped_context checks
    three complete codons on each side plus any shared codon.

    A strict match additionally requires six novel residues, equal terminal
    lengths, unique sequence and continuous mapping through the terminus,
    90% coverage, 80% global identity and 75% identity in each of the exon
    and junction context. A standard-code native product must start with M
    for a strict match. More than eight optima always give matched=False
    and reason='ambiguous_alignment'. With diagnose_ambiguous=True, measure
    all 9 to 2048 optima if their count times the summed protein lengths is
    at most 4 million. The 25 million cell limit applies in both modes.
    """
    try:
        code = _validate_target(source, products, bridge)
        _require(isinstance(homologs, (list, tuple)) and len(homologs) == 2, 'invalid_homolog_pair')
    except (_Invalid, KeyError) as error:
        reason = str(error) if isinstance(error, _Invalid) else 'invalid_target'
        return {part: _empty(end, reason) for part, end in _ENDS}

    result = {}
    for (part, end), product, donor in zip(_ENDS, products, homologs, strict=True):
        row = result[part] = _empty(end)
        try:
            if donor is not None:
                _validate_chain(donor)
                blocks = donor['cds']
                row['donor_span'] = [min(b[0] for b in blocks), max(b[1] for b in blocks)]
            _compare(product, donor, bridge, end, row, diagnose_ambiguous)
            _require(code != 1 or product['protein'].startswith('M'), 'noncanonical_start_codon')
            row.update(matched=True, reason='conserved_terminal_exon')
        except _Invalid as error:
            row['reason'] = str(error)
        except KeyError:
            row['reason'] = 'invalid_homolog'
    return result
