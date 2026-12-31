"""Exercise the input-generation defaults without network access or a lab panel."""
import hashlib
import json
import shlex
import subprocess
import sys
from pathlib import Path

import pytest

from workflow.support import refinement_final_audit, rrna_reference
from workflow.support.entrypoint_config_schema import parse_entrypoint


def test_rfam_publication_is_atomic_and_verified(tmp_path, monkeypatch):
    data = b'# STOCKHOLM 1.0\n#=GF AC RF1\n#=GF SQ 2\nx au.g\ny aUg-\nx c\ny c\n//\n'
    monkeypatch.setattr(rrna_reference, 'SEEDS', {'RF1': hashlib.sha256(data).hexdigest()})
    monkeypatch.setattr(rrna_reference, 'REFERENCE_SHA256', hashlib.sha256(b'>RF1_x\nATGC\n').hexdigest())
    monkeypatch.setattr(rrna_reference, 'download', lambda _: data + b'x')
    with pytest.raises(ValueError, match='checksum mismatch'):
        rrna_reference.resolve(tmp_path)
    assert not list(tmp_path.glob('*/reference.fa'))
    monkeypatch.setattr(rrna_reference, 'download', lambda _: data)
    ref = rrna_reference.resolve(tmp_path)
    assert ref.read_text() == '>RF1_x\nATGC\n'
    monkeypatch.setattr(rrna_reference, 'download', lambda _: pytest.fail('unexpected download'))
    assert rrna_reference.resolve(tmp_path) == ref
    ref.write_text('changed')
    manifest = ref.with_name('manifest.json')
    manifest.write_text(json.dumps(dict(json.loads(manifest.read_text()), sha256=hashlib.sha256(b'changed').hexdigest())))
    with pytest.raises(ValueError, match='Invalid cached'):
        rrna_reference.resolve(tmp_path)


def test_automatic_frozen_panel_precedes_generic_reference(tmp_path):
    panel = tmp_path / 'panel'
    panel.mkdir()
    ref = tmp_path / 'local.fa'
    ref.write_text('>x\nACTG\n')
    cache = tmp_path / 'cache'
    plan = panel / 'plan.json'
    plan.write_text(json.dumps({'request': {'rrna': {'file': str(ref)}}}))
    assert rrna_reference.resolve(cache, donor_plan=panel) == ref
    assert rrna_reference.resolve(cache, rescue_plan=panel) == ref
    for flag in ('--rescue-plan', '--donor-plan'):
        assert subprocess.check_output([sys.executable, rrna_reference.__file__, '--cache', cache, flag, panel],
                                       text=True).strip() == str(ref)
    plan.write_text('{"request": {}}')
    with pytest.raises(ValueError, match='unscreened'):
        rrna_reference.resolve(cache, donor_plan=panel)
    assert not cache.exists()


def test_structural_audit_does_not_report_an_unmeasured_zero(tmp_path):
    cds, pep = tmp_path / 'cds.fa', tmp_path / 'pep.fa'
    cds.write_text('>a\nATGAAATGA\n')
    pep.write_text('>a\nMG\n')
    assert refinement_final_audit.audit(tmp_path / 'out', 'sp', None, cds, pep, 1) == {'translation_mismatch': 1}


@pytest.mark.parametrize('enabled', [True, False])
def test_stage_defaults_and_explicit_overrides(tmp_path, enabled):
    schema = {p.name: p for p in parse_entrypoint('gg_input_generation_entrypoint.sh')}
    for name, value in [('run_gene_model_rescue', '0'), ('run_gene_model_refinement', '0'),
                        ('gene_model_rescue_donor_plan', ''), ('gene_model_rescue_oriongeno_genomewide', '1'),
                        ('gene_model_final_audit', '1'), ('gene_model_protein_evidence', 'auto'),
                        ('gene_model_rescue_rrna_reference', 'auto')]:
        assert schema[name].default == value
        assert schema[name].environment == 'GG_INPUT_' + name.upper()
    workflow = Path(__file__).resolve().parents[1]
    code = (workflow / 'core/gg_input_generation_core.sh').read_text()
    defaults = code[code.index('run_gene_model_refinement='):code.index('require_cds=')]
    helpers = code[code.index('resolve_oriongeno_candidate_inputs() {'):code.index('gene_model_rescue_busco_species() {')]
    refinement = code[code.index('prepare_gene_model_refinement() {'):code.index('finish_gene_model_refinement() {')]
    override = '' if enabled else ('gene_model_rescue_rrna_reference=off; gene_model_protein_evidence=off; '
                                   'gene_model_rescue_oriongeno_genomewide=0; gene_model_final_audit=0')
    script = '\n'.join(('set -euo pipefail', defaults, helpers, refinement, override,
                        'gg_workspace_dir=' + shlex.quote(str(tmp_path)), r'''
gg_workspace_output_dir=/output gg_workspace_input_dir=/input gg_support_dir=/support
GG_TASK_CPUS=2 taxonomy_species_tree=auto omark_db_path=auto
gene_model_rescue_tree="$gg_workspace_dir/tree.nwk"
echo "(T,D);" > "$gene_model_rescue_tree"
gene_model_oriongeno_inputs="/orion inputs.tsv"
gene_model_refinement_inputs=/inputs.tsv
species_cds_dir=/cds species_gff_dir=/gff species_genome_dir=/genome species_busco_short_dir=/busco
mmseqs() { return 97; }
omamer() { return 98; }
workspace_downloads_root() { echo /downloads; }
ensure_uniprot_sprot_mmseqs_db() { echo /db/sp; }
ensure_uniprot_sprot_metadata_tsv() { echo /db/meta; }
ensure_omark_database() { echo /db/oma; }
python() {
  case "$1" in
    */rrna_reference.py) echo rrna >> trace; echo "/local ref.fa" ;;
    */protein_evidence.py)
      [[ " $* " == *" --search-scope decision "* ]] || return 99
      echo pin >> trace; echo "/local db.json" ;;
    *) printf '%s\n' "$@" > "$(basename "$1").args" ;;
  esac
}
prepare_gene_model_rescue
prepare_gene_model_refinement
'''))
    subprocess.run(['bash', '-c', script], check=True, cwd=tmp_path)
    for name in ('rescue_gene_models', 'gene_model_refinement'):
        args = (tmp_path / (name + '.py.args')).read_text().splitlines()
        for flag, path in [('--rrna-reference', '/local ref.fa'), ('--protein-evidence', '/local db.json')]:
            assert (flag in args) == enabled
            if enabled:
                assert args[args.index(flag) + 1] == path
        assert (('--oriongeno-genomewide' if name == 'rescue_gene_models' else '--final-audit') in args) == enabled
    if enabled:
        assert (tmp_path / 'trace').read_text().splitlines() == ['rrna', 'pin']
    else:
        assert not (tmp_path / 'trace').exists()
