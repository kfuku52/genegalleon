import pytest

from workflow.support.refinement_final_audit import coding_issues, junction_issues


def test_review_translation_and_duplicate_without_removing_loci(tmp_path):
    cds, protein = tmp_path / 'coding', tmp_path / 'protein'
    cds.write_text('>a\nATGTGA\n>b\natgtga\n>c\nATGT\n')
    protein.write_text('>a\nM\n>b\nMW\n>c\nM\n')
    assert list(coding_issues(cds, protein, 1)) == [
        ('b', 'identical_cds', 'a'), ('b', 'translation_mismatch', ''), ('c', 'incomplete_codon', '4')]
    assert list(coding_issues(cds, protein, 4))[0][0] == 'a'
    protein.write_text('>c\nM\n')
    with pytest.raises(ValueError, match='Unpaired'):
        list(coding_issues(cds, protein, 1))
    for p in (cds, protein):
        p.write_text('')
    assert not list(coding_issues(cds, protein, 1))


def test_adjacent_coding_blocks_are_reviewed_in_transcription_order(tmp_path):
    path = tmp_path / 'models.gff3'
    path.write_text('seq\tx\tCDS\t1\t4\t.\t+\t0\tParent=a,b\n'
                    'seq\tx\tCDS\t19\t23\t.\t+\t2\tParent=a\n'
                    'seq\tx\tCDS\t20\t24\t.\t+\t0\tParent=b\n'
                    'seq\tx\tCDS\t100\t104\t.\t-\t2\tParent=c\n'
                    'seq\tx\tCDS\t120\t123\t.\t-\t0\tParent=c\n')
    assert list(junction_issues(path)) == [('a', 'short_cds_gap', 'seq:19-23 gap=14'),
                                           ('b', 'cds_phase', 'seq:20-24')]
