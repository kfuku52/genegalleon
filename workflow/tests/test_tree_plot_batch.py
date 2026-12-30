"""Real R worker isolation and equivalent PDF drawing commands."""
import gzip
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

SUPPORT = Path(__file__).resolve().parents[1] / 'support'


@pytest.mark.parametrize('newick', [
    '((a:1,b:2,c:3)x:4,d:5)root;',
    '(a:1,(b:2,c:3)x:4,d:5)root;',
    '((a:1)x:2,b:3)root;',
])
@pytest.mark.parametrize('sister_column', [True, False], ids=['generated-sister', 'missing-sister'])
def test_statistics_to_plot_preserves_all_parent_edges(tmp_path, newick, sister_column):
    import ete4
    import pandas as pd
    from pypdf import PdfReader

    original = tmp_path / 'rooted.nwk'
    original.write_text(newick)
    generated = subprocess.run([sys.executable, str(SUPPORT / 'orthogroup_statistics.py'),
                                '--rooted_tree', str(original)], cwd=tmp_path, capture_output=True, text=True)
    assert generated.returncode == 0, generated.stdout + generated.stderr
    stat = tmp_path / 'orthogroup.branch.tsv'
    if not sister_column:
        table = pd.read_csv(stat, sep='\t', keep_default_na=False)
        table.drop(columns=['sister']).to_csv(stat, sep='\t', index=False)
    before = stat.read_bytes()
    # Source the actual driver, then inspect its reconstructed tree, including
    # the sister-column completion used by the rendering path.
    check = tmp_path / 'render.R'
    check.write_text('.gg_test_args <- commandArgs(TRUE)\n'
                     '.gg_tree_plot_args <- .gg_test_args[-c(1,2)]\n'
                     'source(.gg_test_args[[1]])\n'
                     'ape::write.tree(tree, file=.gg_test_args[[2]], digits=15)\n')
    restored = tmp_path / 'restored.nwk'
    rendered = subprocess.run(['Rscript', str(check), str(SUPPORT / 'stat_branch2tree_plot.r'), str(restored),
        '--stat_branch=' + str(stat), '--max_delta_intron_present=-0.5',
        '--panel_widths_mm=tree:60', '--panel1=tree,bl_rooted,no,no,L',
        '--show_branch_id=no', '--event_method=species_overlap',
        '--species_color_table=PLACEHOLDER', '--pie_chart_value_transformation=identity',
        '--long_branch_display=no'], cwd=tmp_path, capture_output=True, text=True)
    assert rendered.returncode == 0, rendered.stdout + rendered.stderr

    def edges(text):
        tree = ete4.Tree(text, parser=1)
        return {(node.up.name, node.name): node.dist for node in tree.traverse() if node.up is not None}

    assert edges(restored.read_text()) == pytest.approx(edges(newick))
    assert len(PdfReader(tmp_path / 'stat_branch2tree_plot.pdf').pages) == 1
    assert original.read_text() == newick
    assert stat.read_bytes() == before


@pytest.mark.parametrize('metadata', ['package.rds', 'nsInfo.rds'])
def test_installed_ggimage_read_error_is_a_failure_not_an_optional_skip(tmp_path, metadata):
    library = tmp_path / 'library'
    # Copy the actual installed package, then reproduce an unreadable RDS file
    # without changing the runtime library or fabricating a namespace result.
    setup = subprocess.run(['Rscript', '-e',
        "args=commandArgs(TRUE); dir.create(args[1]); "
        "pkg=find.package('ggimage'); "
        "stopifnot(file.copy(pkg,args[1],recursive=TRUE)); "
        "writeLines('truncated RDS',file.path(args[1],'ggimage','Meta',args[2]))",
        str(library), metadata], capture_output=True)
    assert setup.returncode == 0, setup.stderr.decode()
    profile = tmp_path / 'broken-library.Rprofile'
    # Exclude the runtime's healthy copy, including images that install ggimage
    # in .Library. This changes only the isolated R process's library lookup.
    profile.write_text('unlockBinding(".Library",baseenv())\n'
        'assign(".Library",'+json.dumps(str(library))+',baseenv())\n'
        'lockBinding(".Library",baseenv())\n'
        '.libPaths('+json.dumps(str(library))+', include.site=FALSE)\n')
    result = subprocess.run(['Rscript', str(SUPPORT/'stat_branch2tree_plot.r')],
        cwd=tmp_path, capture_output=True,
        env={**os.environ, 'GG_TREE_PLOT_CHECK_GGIMAGE': '1', 'R_PROFILE_USER': str(profile)})
    assert result.returncode == 1, result.stderr.decode()
    assert b'ggimage package is unavailable' not in result.stdout
    assert b'Error' in result.stderr
    assert not (tmp_path/'stat_branch2tree_plot.pdf').exists()


def normalized(path):
    return re.sub(rb'/(CreationDate|ModDate) \([^)]*\)', b'', path.read_bytes())


def test_focused_batch_uses_complete_bundled_package_over_incompatible_installed_copy(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(SUPPORT))
    import focus_hgt_gene_trees as exporter
    from pypdf import PdfReader

    # Reproduce an older installed namespace without modifying the image library.
    old = tmp_path / 'old-source'
    (old / 'R').mkdir(parents=True)
    (old / 'DESCRIPTION').write_text('Package: genegalleon.treevis\nVersion: 0.0.1\n'
        'Title: Incompatible Runtime Fixture\nDescription: An older installed namespace.\n'
        'Author: Fixture\nMaintainer: Fixture <fixture@example.invalid>\nLicense: MIT\n')
    (old / 'NAMESPACE').write_text('export(old_namespace)\n')
    (old / 'R' / 'old.R').write_text('old_namespace = function() TRUE\n')
    old_lib = tmp_path / 'old-library'
    old_lib.mkdir()
    installed = subprocess.run(['R', 'CMD', 'INSTALL', '--library=' + str(old_lib), str(old)], capture_output=True)
    assert installed.returncode == 0, installed.stdout.decode() + installed.stderr.decode()
    monkeypatch.setenv('R_LIBS', str(old_lib))
    check = subprocess.run(['Rscript', '-e', "library(genegalleon.treevis); "
        "stopifnot(!exists('add_focused_hgt_node_marks', asNamespace('genegalleon.treevis'), inherits=FALSE))"],
        capture_output=True)
    assert check.returncode == 0, check.stderr.decode()
    stat = tmp_path / 'focused.tsv'
    stat.write_text('branch_id\tparent\tsister\tchild1\tchild2\tnode_name\tbl_rooted\tso_event\tso_event_parent\thgtfocus_event_count\thgtfocus_node_label\n'
        '4\t-999\t-999\t2\t3\troot\t0\tS\tS\t0\t\n'
        '2\t4\t3\t0\t1\tn4\t1\tS\tS\t1\tHGT1 UFB=90\n'
        '0\t2\t1\t\t\tg1\t1\tL\tS\t0\t\n1\t2\t0\t\t\tg2\t1\tL\tS\t0\t\n'
        '3\t4\t2\t\t\tg3\t2\tL\tS\t0\t\n')
    output = tmp_path / 'focused.pdf'
    args = ['--stat_branch=' + str(stat), '--max_delta_intron_present=-0.5',
        '--panel_widths_mm=tree:60', '--panel1=tree,bl_rooted,no,no,L', '--show_branch_id=no',
        '--event_method=species_overlap', '--species_color_table=PLACEHOLDER',
        '--pie_chart_value_transformation=identity', '--long_branch_display=no']
    exporter.render_native_batch([dict(id='OG1', cwd=str(tmp_path), args=args,
        output=str(output), check_ggimage=False)], tmp_path)
    pages = PdfReader(output).pages
    assert len(pages) == 1 and 'UFB=90' in ''.join(pages[0].extract_text().split())
    assert os.environ['R_LIBS'] == str(old_lib)
    assert not list(tmp_path.glob('treevis-library-*'))


@pytest.fixture
def stub_batch(tmp_path):
    batch = tmp_path / 'tree_plot_batch.r'
    batch.write_bytes((SUPPORT / batch.name).read_bytes())
    (tmp_path / 'stat_branch2tree_plot.r').write_text(
        "cat('ran\\n', file='../renders', append=TRUE)\n"
        "if ('--change-panel' %in% .gg_tree_plot_args) writeLines('changed', '../panel.tsv')\n"
        "writeLines('pdf', 'stat_branch2tree_plot.pdf')\n"
    )
    return batch


@pytest.mark.parametrize('directory', [False, True], ids=['missing', 'directory'])
def test_batch_requires_plan_file(tmp_path, stub_batch, directory):
    plan = tmp_path / 'plan.json'
    if directory:
        plan.mkdir()
    result = subprocess.run(['Rscript', stub_batch, plan], cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode != 0 and 'Plot plan is missing or is a directory' in result.stderr, result.stderr
    assert not (tmp_path / 'plan.json.results.json').exists()


@pytest.mark.parametrize(('problem', 'message'), [
    ('named-jobs', 'Expected a JSON array'),
    ('named-args', 'Expected an args array'),
    ('receipt-directory', 'Plot result path is a directory'),
])
def test_batch_rejects_plan_before_any_render(tmp_path, stub_batch, problem, message):
    stat = tmp_path / 'stat.tsv'
    stat.write_text('input')
    jobs = [dict(id=name, cwd=str(tmp_path), args=[f'--stat_branch={stat}'],
                 output=str(tmp_path / f'{name}.pdf'), check_ggimage=False) for name in ('first', 'last')]
    (tmp_path / 'first.pdf').write_text('prior PDF')
    receipt = tmp_path / 'plan.json.results.json'
    if problem == 'receipt-directory':
        receipt.mkdir()
    else:
        receipt.write_text('prior receipt')
    if problem == 'named-jobs':
        jobs = {job['id']: job for job in jobs}
    elif problem == 'named-args':
        jobs[-1]['args'] = {'stat': f'--stat_branch={stat}'}
    (tmp_path / 'plan.json').write_text(json.dumps(jobs))
    before = {p: p.read_bytes() for p in tmp_path.iterdir() if p.is_file()}
    result = subprocess.run(['Rscript', stub_batch, 'plan.json'], cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode != 0 and message in result.stderr, result.stderr
    assert not (tmp_path / 'renders').exists()
    assert {p: p.read_bytes() for p in tmp_path.iterdir() if p.is_file()} == before


@pytest.mark.parametrize(('first', 'last', 'conflict'), [
    ('new.pdf', 'plan.json.results.json/family.pdf', True),
    ('new.pdf', 'new.pdf/sub/child.pdf', True),
    ('new.pdf/sub/child.pdf', 'new.pdf', True),
    ('new.pdf', 'new.pdf2/child.pdf', False),
])
def test_batch_destination_parents(tmp_path, stub_batch, first, last, conflict):
    stat = tmp_path / 'stat.tsv'
    stat.write_text('input')
    jobs = [dict(id=name, cwd=str(tmp_path), args=[f'--stat_branch={stat}'],
                 output=str(tmp_path / name), check_ggimage=False) for name in (first, last)]
    (tmp_path / 'plan.json').write_text(json.dumps(jobs))
    receipt = tmp_path / 'plan.json.results.json'
    result = subprocess.run(['Rscript', stub_batch, 'plan.json'], cwd=tmp_path, capture_output=True, text=True)
    if conflict:
        assert result.returncode != 0 and 'Conflicting plot batch paths' in result.stderr, result.stderr
        assert not (tmp_path / 'renders').exists()
        assert not receipt.exists() and not (tmp_path / 'new.pdf').exists()
    else:
        assert result.returncode == 0, result.stderr
        assert (tmp_path / first).read_bytes() == (tmp_path / last).read_bytes() == b'pdf\n'
        assert [row['id'] for row in json.loads(receipt.read_text())['results']] == [first, last]


def test_batch_late_receipt_conflict_keeps_pdf_and_cleans_only_its_stage(tmp_path, stub_batch):
    folder = tmp_path / 'batch[1]'
    folder.mkdir()
    plan = folder / 'plan.json'
    other = folder / '.gg-plot-results-other'
    other.write_text('unrelated')
    stat = tmp_path / 'stat.tsv'
    stat.write_text('input')
    receipt = folder / 'plan.json.results.json'
    with (tmp_path / 'stat_branch2tree_plot.r').open('a') as renderer:
        renderer.write(f'dir.create({json.dumps(str(receipt))})\n')
    output = tmp_path / 'family.pdf'
    plan.write_text(json.dumps([dict(id='family', cwd=str(tmp_path), args=[f'--stat_branch={stat}'],
                                     output=str(output), check_ggimage=False)]))
    result = subprocess.run(['Rscript', stub_batch, plan], cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode != 0 and 'Result publication failed' in result.stderr, result.stderr
    assert output.read_bytes() == b'pdf\n'
    assert receipt.is_dir()
    assert set(folder.iterdir()) == {plan, receipt, other}
    assert other.read_text() == 'unrelated'


@pytest.mark.parametrize(('middle_output', 'last_arg'), [
    ('middle,stat.tsv', None),
    ('last.tsv', None),
    ('panel.tsv', '--panel2=domain,{root}/linked.tsv'),
    ('panel.tsv', '--panel2=alignment,{root}/last.tsv,{root}/panel.tsv'),
    ('family,1.fa.gz', '--panel11=alignment,{root}/family%2C1.fa.gz'),
    ('missing.tsv', '--convergence={root}/panel.tsv,{root}/missing.tsv'),
    ('plan.json', None),
    ('tree_plot_batch.r', None),
    ('stat_branch2tree_plot.r', None),
    ('plan.json.results.json', None),
    ('middle.pdf', '--panel2=domain,{root}/plan.json.results.json'),
    ('./first.pdf', None),
    ('new/../first.pdf', None),
    ('new/../alias/first.pdf', None),
    ('alias/new/last.pdf', None),
])
def test_batch_path_conflict_precedes_all_rendering_and_publication(tmp_path, stub_batch, middle_output, last_arg):
    (tmp_path / 'alias').symlink_to(tmp_path, target_is_directory=True)
    (tmp_path / 'linked.tsv').symlink_to(tmp_path / 'panel.tsv')
    (tmp_path / 'family,1.fa.gz').write_bytes(gzip.compress(b'>g1\nACGT\n'))
    (tmp_path / 'family%2C1.fa.gz').symlink_to('family,1.fa.gz')
    for name in ('first.pdf', 'first.tsv', 'middle,stat.tsv', 'last.tsv', 'panel.tsv', 'plan.json.results.json'):
        (tmp_path / name).write_text('original ' + name)
    jobs = [
        dict(id=family, cwd=str(tmp_path), args=[f'--stat_branch={tmp_path}/{stat}'],
             output=f'{tmp_path}/{output}', check_ggimage=False)
        for family, stat, output in [('first', 'first.tsv', 'first.pdf'), ('middle', 'middle,stat.tsv', middle_output),
                                     ('last', 'last.tsv', 'new/last.pdf')]
    ]
    if last_arg:
        jobs[-1]['args'].append(last_arg.format(root=tmp_path))
    (tmp_path / 'plan.json').write_text(json.dumps(jobs))
    before = {p: p.read_bytes() for p in tmp_path.iterdir() if p.is_file()}
    result = subprocess.run(['Rscript', stub_batch, 'plan.json'], cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode != 0 and 'Conflicting plot batch paths' in result.stderr, result.stderr
    assert not (tmp_path / 'renders').exists()
    assert not (tmp_path / 'new').exists()
    assert (tmp_path / 'family%2C1.fa.gz').is_symlink()
    assert {p: p.read_bytes() for p in tmp_path.iterdir() if p.is_file()} == before


def test_batch_shared_inputs_new_directories_and_panel_change(tmp_path, stub_batch):
    stat = tmp_path / 'stat,branch.tsv'
    stat.write_text('shared')
    (tmp_path / 'panel.tsv').write_text('original panel')
    prior = tmp_path / 'prior.pdf'
    prior.write_bytes(b'prior')
    jobs = [dict(id=family, cwd=str(tmp_path), args=[f'--stat_branch={stat}'],
                 output=f'{tmp_path}/{output}', check_ggimage=False)
            for family, output in [('one', 'new/./one.pdf'), ('bad', 'prior.pdf'), ('two', 'two.pdf')]]
    jobs[1]['args'].extend([f'--panel2=domain,{tmp_path}/panel.tsv', '--change-panel'])
    # An existing comma filename is one input. Its prefix can be a distinct PDF.
    colors = tmp_path / 'two.pdf,colors.tsv'
    colors.write_text('colors')
    jobs[2]['args'].append(f'--species_color_table={colors}')
    (tmp_path / 'plan.json').write_text(json.dumps(jobs))
    result = subprocess.run(['Rscript', stub_batch, 'plan.json'], cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode == 1, result.stderr
    report = json.loads((tmp_path / 'plan.json.results.json').read_text())
    assert report['schema'] == 'genegalleon-plot-batch-result-v1'
    assert report['completion_evidence'] is False
    assert [(row['id'], row['output'], row['exit_code']) for row in report['results']] == [
        (job['id'], job['output'], code) for job, code in zip(jobs, [0, 1, 0], strict=True)]
    assert report['results'][1]['detail'] == 'Plot input changed before publication'
    assert prior.read_bytes() == b'prior'
    assert (tmp_path / 'new/one.pdf').read_bytes() == (tmp_path / 'two.pdf').read_bytes() == b'pdf\n'


def test_batch_failed_publication_cleans_scratch_and_stage_in_bracketed_cwd(tmp_path):
    import shutil
    batch = shutil.copy2(SUPPORT / 'tree_plot_batch.r', tmp_path)
    (tmp_path / 'stat_branch2tree_plot.r').write_text(
        "sibling = file.path(dirname(dirname(getwd())), 'family1', basename(getwd()))\n"
        "dir.create(sibling, recursive=TRUE)\n"
        "writeLines('unrelated', file.path(sibling, 'sentinel'))\n"
        "writeLines('pdf', 'stat_branch2tree_plot.pdf')\n"
    )
    stat = tmp_path / 'stat.tsv'
    stat.write_text('input')
    cwd = tmp_path / 'family[1]'
    output = cwd / 'blocked.pdf'
    output.mkdir(parents=True)  # A staged PDF cannot replace a directory.
    plan = tmp_path / 'plan.json'
    plan.write_text(json.dumps([{'id': 'family', 'cwd': str(cwd), 'args': [f'--stat_branch={stat}'],
                                 'output': str(output), 'check_ggimage': False}]))
    result = subprocess.run(['Rscript', batch, str(plan)], cwd=tmp_path, capture_output=True)
    assert result.returncode == 1, result.stderr.decode()
    receipts = json.loads(Path(str(plan) + '.results.json').read_text())
    assert receipts['results'][0]['detail'] == 'PDF publication failed'
    sentinels = (tmp_path / 'family1').glob('gg-plot-*/sentinel')
    assert [path.read_text() for path in sentinels] == ['unrelated\n']
    assert list(cwd.iterdir()) == [output]


def tree_plot_example(tmp_path):
    stat = tmp_path/'stat.tsv'
    stat.write_text('branch_id\tparent\tsister\tchild1\tchild2\tnode_name\tbl_rooted\tso_event\tso_event_parent\n'
        '4\t-999\t-999\t2\t3\troot\t0\tS\tS\n2\t4\t3\t0\t1\tn4\t1\tS\tS\n'
        '0\t2\t1\t\t\tg1\t1\tL\tS\n1\t2\t0\t\t\tg2\t1\tL\tS\n3\t4\t2\t\t\tg3\t2\tL\tS\n')
    args = ['--stat_branch='+str(stat), '--max_delta_intron_present=-0.5', '--panel_widths_mm=tree:60',
            '--panel1=tree,bl_rooted,no,no,L', '--show_branch_id=no', '--event_method=species_overlap',
            '--species_color_table=PLACEHOLDER', '--pie_chart_value_transformation=identity', '--long_branch_display=no']
    domain = tmp_path/'domain.tsv'
    domain.write_text('qacc\tsacc\tstitle\tqlen\tslen\tqstart\tqend\n'
                      'g1\tPF0001\tPF0001,Domain_A\t30\t300\t1\t10\n')
    fasta = tmp_path/'alignment.fa'
    fasta.write_text(''.join(f'>g{i}\n' + 'ACGT'*21 + 'ACGTAA\n' for i in range(1,4)))
    return args, domain, fasta


@pytest.mark.parametrize('kind', ['alignment', 'domain'])
def test_batch_rejects_direct_cli_escapes_before_reading_or_overwriting_panel(tmp_path, kind):
    from workflow.support import csubst_site_wrapper as wrapper

    args, domain, fasta = tree_plot_example(tmp_path)
    folder = tmp_path / 'family,1'
    folder.mkdir()
    alias = tmp_path / 'alias'
    alias.symlink_to(folder, target_is_directory=True)
    alignment = folder / 'a.fa.gz'
    alignment.write_bytes(gzip.compress(fasta.read_bytes()))
    table = folder / 'domain.tsv'
    table.write_bytes(domain.read_bytes())
    panels = wrapper.build_tree_plot_panel_args(str(table), 'csubst.fasta', '5', str(alignment))
    panel = next(arg for arg in panels if f'={kind}_urlencoded,' in arg)
    # Neither the real path nor its directory alias is the literal %2C token
    # checked by the worker. Decoding it here would let a PDF replace the input.
    output = alignment if kind == 'alignment' else alias / table.name
    before = {p: p.read_bytes() for p in folder.iterdir()}
    plan = tmp_path / 'plan.json'
    plan.write_text(json.dumps([dict(id='family', cwd=str(tmp_path), args=[*args, panel],
                                     output=str(output), check_ggimage=False)]))
    result = subprocess.run(['Rscript', str(SUPPORT / 'tree_plot_batch.r'), str(plan)],
                            cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode == 1, result.stderr
    assert 'Loading infiles.' not in result.stdout and 'Starting tree plot.' not in result.stdout
    receipt = json.loads((tmp_path / 'plan.json.results.json').read_text())
    assert receipt['results'][0]['exit_code'] == 1
    assert 'URL-encoded panel paths require direct Rscript invocation' in receipt['results'][0]['detail']
    assert alias.is_symlink() and alias.resolve() == folder.resolve()
    assert {p: p.read_bytes() for p in folder.iterdir()} == before


@pytest.mark.parametrize('paired', [False, True], ids=['trimmed', 'trimmed-and-untrimmed'])
def test_csubst_gzip_panels_under_comma_root_match_plain_render(tmp_path, paired):
    from workflow.support import csubst_site_wrapper as wrapper

    args, domain, fasta = tree_plot_example(tmp_path)
    root = tmp_path / 'family,1 %2C'
    output = tmp_path / 'output'
    output.mkdir()
    rpsblast = Path(wrapper.get_rpsblast_path(str(root), 'OG'))
    rpsblast.parent.mkdir(parents=True)
    rpsblast.write_bytes(domain.read_bytes())
    target = root / 'data'
    data = gzip.compress(fasta.read_bytes())
    target.write_bytes(data)
    trimmed = root / 'clipkit/OG_cds.clipkit.fa.gz'
    trimmed.parent.mkdir()
    trimmed.symlink_to(target)
    if paired:
        untrimmed = root / 'mafft/OG_cds.aln.fa.gz'
        untrimmed.parent.mkdir()
        untrimmed.write_bytes(data)

    def render(cwd, panels):
        result = subprocess.run(['Rscript', str(SUPPORT/'stat_branch2tree_plot.r'), *args, *panels],
                                cwd=cwd, capture_output=True)
        assert result.returncode == 0, result.stderr.decode()
        assert b'Adding alignment column' in result.stdout and b'Input alignment is empty' not in result.stdout
        assert (b'Untrimmed alignment was not provided' in result.stdout) == (not paired)
        return normalized(cwd / 'stat_branch2tree_plot.pdf')

    reference = render(tmp_path, [f'--panel9=domain,{domain}', f'--panel11=alignment,{fasta}' +
                                  (f',{fasta}' if paired else '')])
    panels = wrapper.build_tree_plot_panel_args(
        str(rpsblast), 'csubst.fasta', '5',
        wrapper.get_alignment_for_tree_plot(str(root), 'OG', str(output)),
        wrapper.get_untrimmed_alignment_for_tree_plot(str(root), 'OG', str(output)),
    )
    assert render(output, [arg for arg in panels if arg.startswith(('--panel9=', '--panel11='))]) == reference
    assert trimmed.is_symlink() and target.read_bytes() == data
    if paired:
        assert untrimmed.read_bytes() == data
    assert not list(output.glob('*.plot.fasta'))


def test_batch_render_matches_cli_and_recovers_from_one_family_error(tmp_path):
    (tmp_path/'identity').write_text('a file named like a scalar option')
    (tmp_path/'tree').mkdir()
    args, domain, fasta = tree_plot_example(tmp_path)
    baseline = subprocess.run(['Rscript', str(SUPPORT/'stat_branch2tree_plot.r'), *args], cwd=tmp_path,
        env={**os.environ, 'GG_TREE_PLOT_CHECK_GGIMAGE':'1'}, capture_output=True)
    assert baseline.returncode == 0, baseline.stderr.decode()
    expected = normalized(tmp_path/'stat_branch2tree_plot.pdf')
    rich = [*args,'--panel2=domain,'+str(domain),'--panel3=alignment,'+str(fasta)+','+str(fasta)]
    rendered = subprocess.run(['Rscript',str(SUPPORT/'stat_branch2tree_plot.r'),*rich],cwd=tmp_path,capture_output=True)
    assert rendered.returncode == 0, rendered.stderr.decode()
    expected_rich = normalized(tmp_path/'stat_branch2tree_plot.pdf')
    compressed = gzip.compress(fasta.read_bytes())
    # Ordinary batch paths keep literal percent escapes, including on gzip links.
    trimmed = tmp_path/'trimmed%2C.fa.gz'
    target = tmp_path/'trimmed-data'
    target.write_bytes(compressed)
    trimmed.symlink_to(target.name)
    untrimmed = tmp_path/'untrimmed.fa.gz'
    untrimmed.write_bytes(compressed)
    compressed_args = [*rich[:-1], f'--panel3=alignment,{trimmed},{untrimmed}']
    stale = tmp_path/'bad.pdf'
    stale.write_bytes(b'preserve existing failed output')
    jobs = [{'id':str(i), 'cwd':str(tmp_path), 'args':args, 'output':str(tmp_path/f'{i}.pdf')} for i in (0,2)]
    jobs[0]['args'] = rich
    jobs[0]['check_ggimage'] = False  # Focused replay preserves its direct CLI dependency policy.
    jobs[1]['check_ggimage'] = True   # A later standard job must retain its own policy.
    jobs.append({'id':'gzip', 'cwd':str(tmp_path), 'args':compressed_args,
                 'output':str(tmp_path/'gzip.pdf'), 'check_ggimage':False})
    jobs.insert(1, {'id':'bad', 'cwd':str(tmp_path), 'args':['--stat_branch='+str(tmp_path/'missing.tsv')],
                    'output':str(stale)})
    plan = tmp_path/'plan.json'
    plan.write_text(json.dumps(jobs))
    result = subprocess.run(['Rscript', str(SUPPORT/'tree_plot_batch.r'), str(plan)], capture_output=True)
    assert result.returncode == 1, result.stderr.decode()
    receipts = json.loads(Path(str(plan)+'.results.json').read_text())
    assert receipts['completion_evidence'] is False
    assert [(row['id'],row['exit_code']) for row in receipts['results']] == [('0',0),('bad',1),('2',0),('gzip',0)]
    assert stale.read_bytes() == b'preserve existing failed output'
    assert normalized(tmp_path/'0.pdf') == expected_rich
    assert normalized(tmp_path/'gzip.pdf') == expected_rich
    assert trimmed.is_symlink() and target.read_bytes() == untrimmed.read_bytes() == compressed
    assert normalized(tmp_path/'2.pdf') == expected
    assert not list(tmp_path.glob('gg-plot-*'))



@pytest.mark.parametrize('changed', ['renderer', 'stat_branch'])
def test_batch_rejects_source_or_input_change_before_pdf_publication(tmp_path, changed):
    import shutil
    copied = tmp_path/'support'
    copied.mkdir()
    for name in ('stat_branch2tree_plot.r','tree_plot_batch.r'):
        shutil.copy2(SUPPORT/name, copied/name)
    stat = tmp_path/'stat,branch.tsv'
    stat.write_text('branch_id\tparent\tsister\tchild1\tchild2\tnode_name\tbl_rooted\tso_event\tso_event_parent\n'
        '4\t-999\t-999\t2\t3\troot\t0\tS\tS\n2\t4\t3\t0\t1\tn4\t1\tS\tS\n'
        '0\t2\t1\t\t\tg1\t1\tL\tS\n1\t2\t0\t\t\tg2\t1\tL\tS\n3\t4\t2\t\t\tg3\t2\tL\tS\n')
    renderer = copied/'stat_branch2tree_plot.r'
    target = renderer if changed == 'renderer' else stat
    profile = tmp_path/'profile.R'
    profile.write_text("setHook(packageEvent('cowplot','onLoad'), function(...) {\n"
        " ns=asNamespace('cowplot'); original=get('save_plot',ns); unlockBinding('save_plot',ns)\n"
        " assign('save_plot',function(...) { result=original(...); cat('# changed\\n',file="+
        json.dumps(str(target))+",append=TRUE); result },ns); lockBinding('save_plot',ns)\n})\n")
    output = tmp_path/'preserve.pdf'
    output.write_bytes(b'existing PDF')
    plan = tmp_path/'mutation.json'
    plan.write_text(json.dumps([{'id':'family','cwd':str(tmp_path),'output':str(output),
        'args':['--stat_branch='+str(stat),'--max_delta_intron_present=-0.5',
                '--panel_widths_mm=tree:60','--panel1=tree,bl_rooted,no,no,L',
                '--show_branch_id=no','--event_method=species_overlap',
                '--species_color_table=PLACEHOLDER','--pie_chart_value_transformation=identity',
                '--long_branch_display=no']}]))
    result = subprocess.run(['Rscript',str(copied/'tree_plot_batch.r'),str(plan)],capture_output=True,
                            env={**os.environ,'R_PROFILE_USER':str(profile)})
    assert result.returncode == 1, result.stderr.decode()
    receipts = json.loads(Path(str(plan)+'.results.json').read_text())
    assert receipts['results'][0]['exit_code'] == 1
    expected = 'Renderer source' if changed == 'renderer' else 'Plot input'
    assert expected+' changed before publication' in receipts['results'][0]['detail']
    assert output.read_bytes() == b'existing PDF'
