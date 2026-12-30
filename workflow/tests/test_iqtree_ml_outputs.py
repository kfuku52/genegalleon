"""Run the actual inference stages and verify ML topology publication and reuse."""
import gzip
import json
import os
import random
import subprocess
import sys
from pathlib import Path

import ete4
import pytest

ROOT = Path(__file__).resolve().parents[2]
SUPPORT = ROOT / 'workflow/support'


def stage_body(stage):
    if stage == 'gene':
        core = (ROOT / 'workflow/core/gg_gene_evolution_core.sh').read_text()
        start = core.index('task="IQ-TREE"')
        # Include the NWKIT serializer identity consumed by GeneRax provenance.
        end = core.index('task="Gene tree rooting"', start)
    else:
        core = (ROOT / 'workflow/core/gg_genome_evolution_core.sh').read_text()
        model, label = ('Protein', 'protein') if stage == 'protein' else ('DNA', 'DNA')
        start = core.index(f'task="IQ-TREE of the concatenated alignment with a {model}')
        end = core.index(f'task="Rooting of IQ-TREE\'s {label} tree"', start)
    return core[start:end]


PRELUDE = '''set -euo pipefail
run_iqtree=1
run_concat_iqtree_protein=1
run_concat_iqtree_dna=1
input_sequence_mode=protein
genetic_code=1
gene_tree_model=LG
tree_fit_model=""
protein_model=LG
nucleotide_model=GTR+G
GG_TASK_CPUS=1
GG_MEM_TOOL_GB=1
og_id=OG0001
species_tree_iqtree_taxa=''
species_tree_topology_constraint=''
species_tree_topology_constraint_scope=complete
disable_if_no_input_file() { :; }
gg_step_start() { :; }
gg_step_skip() { :; }
gg_artifact_contract_init() {
  local -n contract=$1
  contract=(--step "$2" --family-id "$3" --manifest "$4"
    --logical-root "$dir_output_active" --workspace-root "$gg_workspace_dir")
}
gg_artifact_prepare_stage() {
  printf -v "$1" 1
  printf '%s\\n' "${@:3}" > "$dir_tmp/contract.txt"
  printf '%s\\n' "$artifact_legacy_policy" > "$dir_tmp/legacy-policy.txt"
}
gg_artifact_record() { :; }
gg_count_fasta_records() { seqkit seq --threads 1 "$1" | grep -c '^>'; }
ensure_dir() { mkdir -p "$1"; }
assert_gene_evolution_aa_model_for_protein_mode() { :; }
build_iqtree_mem_args() { IQTREE_MEM_ARGS=(-mem 1G); }
cp_out() { printf '%s\\n' "$1" > "$dir_tmp/published-source.txt"; cp "$1" "$2"; }
'''


def write_alignment(path, stage, ntaxa):
    # Deterministic synthetic substitutions on three pairs of tips. No external
    # sequences or scientific fixture regeneration are involved.
    rng = random.Random(54)
    alphabet = 'ACGT' if stage == 'dna' else 'ACDEFGHIKLMNPQRSTVWY'
    ancestor = [rng.choice(alphabet) for _ in range(240)]

    def mutate(sequence, probability):
        return [rng.choice(alphabet.replace(base, '')) if rng.random() < probability else base
                for base in sequence]

    sequences = []
    for _ in range(3):
        pair = mutate(ancestor, 0.12)
        sequences.extend(mutate(pair, 0.04) for _ in range(2))
    path.write_text(''.join(f'>{name}\n{"".join(sequence)}\n'
                            for name, sequence in zip('ABCDEF'[:ntaxa], sequences[:ntaxa], strict=True)))


def assert_contract_requires_regeneration(tmp_path, parameter):
    args = (tmp_path / 'contract.txt').read_text().splitlines()
    assert parameter in args
    old_args = list(args)
    index = old_args.index(parameter)
    del old_args[index - 1:index + 1]

    def provenance(action, parameters):
        return subprocess.run([sys.executable, str(SUPPORT / 'artifact_provenance.py'), action, *parameters],
                              cwd=tmp_path, capture_output=True, text=True)

    recorded = provenance('record', old_args)
    assert recorded.returncode == 0, recorded.stderr
    assert provenance('needs-run', args).returncode == 3
    assert provenance('needs-run', args + ['--stale-policy', 'rebuild']).returncode == 0
    current = provenance('record', args)
    assert current.returncode == 0, current.stderr
    assert provenance('needs-run', args).returncode == 1


@pytest.mark.parametrize('stage,generax,ntaxa,fast_threshold,bootstrap,compressed', [
    ('gene', 0, 6, 2000, True, False),
    ('gene', 1, 6, 2000, False, False),
    ('gene', 0, 6, 5, False, False),
    ('gene', 0, 3, 2000, False, False),
    ('protein', 0, 6, 2000, True, False),
    ('dna', 0, 6, 2000, True, False),
    ('protein', 0, 3, 2000, False, True),
    ('dna', 0, 3, 2000, False, True),
])
def test_native_stages_publish_ml_tree_and_invalidate_consensus_contract(
        tmp_path, stage, generax, ntaxa, fast_threshold, bootstrap, compressed):
    alignment = tmp_path / 'input.fa'
    write_alignment(alignment, stage, ntaxa)
    output_dir = tmp_path / 'output'
    output_dir.mkdir()
    published = output_dir / 'iqtree_tree' / 'OG0001_iqtree.nwk'
    published.parent.mkdir()
    iqtree_dir = output_dir / 'iqtree'
    if compressed:
        data = gzip.compress(alignment.read_bytes())
        alignment = tmp_path / 'inputs' / 'input.fa.gz'
        alignment.parent.mkdir()
        alignment.write_bytes(data)
        iqtree_dir.mkdir()
        prefix = 'tmp.concat.pep.input.fasta' if stage == 'protein' else 'tmp.concat.cds.input.fasta'
        (iqtree_dir / prefix).write_text('unrelated')
    concat = str(alignment.relative_to(tmp_path)) if compressed else str(alignment)
    env = dict(os.environ, gg_support_dir=str(SUPPORT), gg_workspace_dir=str(tmp_path),
        dir_output_active=str(output_dir), dir_tmp=str(tmp_path),
        genome_evolution_provenance_dir=str(output_dir),
        file_og_trimmed_aln_analysis=str(alignment), file_og_iqtree_tree=str(published),
        file_concat_pep=concat, file_concat_cds=concat,
        dir_concat_iqtree_pep=str(iqtree_dir), dir_concat_iqtree_dna=str(iqtree_dir),
        file_concat_iqtree_pep=str(published), file_concat_iqtree_dna=str(published),
        run_generax=str(generax), iqtree_fast_mode_gt=str(fast_threshold), artifact_legacy_policy='adopt')
    fixed = stage == 'gene' and bootstrap
    if fixed:
        env['iqtree_search_threads'] = '1'
    completed = subprocess.run(['bash', '-c', PRELUDE + stage_body(stage)], env=env,
                               cwd=tmp_path, capture_output=True, text=True)
    assert completed.returncode == 0, completed.stdout + completed.stderr
    if stage != 'gene':
        # A requested rebuild must replace a completed IQ-TREE checkpoint too.
        rebuilt = subprocess.run(['bash', '-c', PRELUDE + stage_body(stage)], env=env,
                                 cwd=tmp_path, capture_output=True, text=True)
        assert rebuilt.returncode == 0, rebuilt.stdout + rebuilt.stderr
    source = Path((tmp_path / 'published-source.txt').read_text().strip())
    if not source.is_absolute():
        source = (tmp_path if stage == 'gene' else iqtree_dir) / source
    assert source.suffix == '.treefile'
    large_gene_search = stage == 'gene' and ntaxa > fast_threshold
    if large_gene_search:
        assert source == output_dir / 'tmp/0_OG0001/iqtree/search.treefile'
        assert not source.parent.exists()
    else:
        assert published.read_bytes() == source.read_bytes()
    assert (tmp_path / 'legacy-policy.txt').read_text().strip() == 'rebuild'
    tree = ete4.Tree(published.read_text(), parser=0)
    assert set(tree.leaf_names()) == set('ABCDEF'[:ntaxa])
    internal = [node for node in tree.traverse() if node.up is not None and not node.is_leaf]
    if bootstrap:
        assert internal and all(node.support is not None and 0 <= node.support <= 100 for node in internal)
        assert source.with_suffix('.contree').is_file()
    log = completed.stdout if large_gene_search else source.with_suffix('.log').read_text()
    if compressed:
        assert f'-s {alignment} ' in log and f'-pre {prefix} ' in log
        assert source == iqtree_dir / (prefix + '.treefile')
        assert (iqtree_dir / prefix).read_text() == 'unrelated'
        assert list(alignment.parent.iterdir()) == [alignment] and alignment.read_bytes() == data
    if fixed:
        assert '-T 1' in log and '--threads-max' not in log
        assert 'search_threads=1' in (tmp_path / 'contract.txt').read_text().splitlines()
    elif stage == 'gene' and not large_gene_search:
        assert '-T AUTO --threads-max 1' in log
        assert 'search_threads=' not in (tmp_path / 'contract.txt').read_text()
    assert ('--ufboot 1000' in log) == bootstrap
    assert ('--fast' in log) == (stage == 'gene' and ntaxa > fast_threshold)

    # Exercise the actual provenance comparison with the stage's declared
    # arguments: an old selection contract must stop or request a rebuild.
    previous = published.read_bytes()
    assert_contract_requires_regeneration(tmp_path, 'tree_output=treefile')
    assert published.read_bytes() == previous


@pytest.mark.parametrize('stage', ['astral', 'iq2mc'])
@pytest.mark.parametrize('case', ['gzip', 'plain', 'empty', 'truncated', 'crc', 'trailing-junk', 'tool-failure'])
def test_branch_length_and_dating_input_stays_compressed_in_scratch(tmp_path, stage, case):
    core = (ROOT / 'workflow/core/gg_genome_evolution_core.sh').read_text()
    filename = 'concat.cds.trimal.fa' if case == 'plain' else 'concat.cds.trimal.fa.gz'
    source = tmp_path / 'input data' / filename
    source.parent.mkdir()
    fasta = b'>A\nATA\n>B\nAGT\n>C\nATT\n'
    compressed = gzip.compress(fasta)
    data = {
        'plain': fasta,
        'empty': b'',
        'truncated': compressed[:-3],
        'crc': compressed[:-8] + bytes([compressed[-8] ^ 1]) + compressed[-7:],
        'trailing-junk': compressed + b'junk',
    }.get(case, compressed)
    source.write_bytes(data)
    (tmp_path / 'tree').write_text('(A,B,C);\n')
    stale = tmp_path / 'tmp.astral.dna.concat.fasta'
    stale.write_text('unrelated')
    # IQ-TREE can accept trailing junk. Separately simulate a nonzero exit
    # after writing plausible outputs from a valid alignment.
    script = r'''set -euo pipefail
dir_tmp=$PWD
file_concat_cds=$1
iqtree_status=$2
GG_TASK_CPUS=2
iqtree_full_mem_args=(-mem 1G)
cp_out() { cp "$1" "$2"; }
iqtree() {
  printf '%s\n' "$PWD" "$@" > "$dir_tmp/args"
  while [[ $1 != --prefix ]]; do shift; done
  if [[ "$2" == iq2mc ]]; then
    for file in iq2mc.{mcmctree.ctl,mcmctree.hessian,rooted.nwk,dummy.phy}; do echo result > "$file"; done
  else
    echo '(A,B,C);' > "$2.treefile"
  fi
  return "$iqtree_status"
}
'''
    if stage == 'astral':
        start = core.index('remove_iqtree_scratch() {')
        script += core[start:core.index('orthofinder_output_directory_cleanup() {', start)] + r'''
python() { cp "$5" "$7"; }
root_species_tree() { cp "$1" "$2"; }
nwkit() { cp "$3" "${!#}"; }
optimize_astral_tree_branch_lengths tree "$file_concat_cds" GTR published dna || exit 1
'''
    else:
        parameters = tmp_path / 'mcmctree_parameter_estimation'
        parameters.mkdir()
        sentinels = [parameters / name for name in ('.unrelated', 'iq2mc.input.fasta')]
        for sentinel in sentinels:
            sentinel.write_text('keep')
        outputs = [parameters / ('iq2mc.' + suffix) for suffix in
                   ('mcmctree.ctl', 'mcmctree.hessian', 'rooted.nwk', 'dummy.phy')]
        for output in outputs:
            output.write_text('stale')
        start = core.index('task="IQ2MC step 2 (')
        script += core[core.index('clear_directory_contents_safe() {'):core.index('sync_genome_busco_summary_table_from_shared() {')]
        script += 'dir_species_tree=$PWD\n'
        script += core[core.index('file_iq2mc_prefix='):core.index('file_mcmctree_raw_output=')]
        script += r'''
source "$3/gg_util/07_execution_runtime.sh"
genome_evolution_provenance_dir=$PWD
run_mcmctree1=1
file_constrained_tree=tree
nucleotide_model=GTR
iq2mc_binary=iqtree
mcmc_birth_death_sampling=1
mcmc_clock_model=2
mcmc_burnin=10
mcmc_sampfreq=1
mcmc_nsample=20
gg_step_start() { :; }
ensure_dir() { mkdir -p "$1"; }
gg_artifact_contract_init() { iq2mc_provenance_args=(contract); }
gg_artifact_prepare_stage() { printf -v "$1" 1; }
normalize_iq2mc_constraint_tree() { test -s "$1"; }
resolve_mcmctree_time_scale_factor() { echo 1; }
scale_mcmctree_calibrations_file() { cp "$1" "$2"; }
scale_mcmctree_ctl_rootage_file() { cp "$1" "$2"; }
gg_artifact_record() { echo "$1" > published; }
''' + core[start:core.index('task="IQ2MC step 3 (', start)]
    success = case in ('gzip', 'plain')
    tool_status = '17' if case == 'tool-failure' else '0'
    result = subprocess.run(['bash', '-c', script, stage, str(source.relative_to(tmp_path)), tool_status, str(SUPPORT)],
                            cwd=tmp_path, capture_output=True, text=True, timeout=30)
    assert (result.returncode == 0) == success, result.stdout + result.stderr
    assert list(source.parent.iterdir()) == [source] and source.read_bytes() == data
    assert stale.read_text() == 'unrelated'
    assert (tmp_path / 'published').is_file() == success
    assert not list(tmp_path.glob('tmp.iq2mc.work.*'))
    assert not list(tmp_path.glob('tmp.astral.dna.optimized.*'))
    if stage == 'iq2mc':
        assert all(sentinel.read_text() == 'keep' for sentinel in sentinels)
        for output in outputs:
            if success:
                assert output.read_text() == 'result\n'
            else:
                assert not output.exists()
    if case in ('empty', 'truncated', 'crc', 'trailing-junk'):
        assert 'Invalid gzip alignment' in result.stderr
        assert not (tmp_path / 'args').exists()
        return
    cwd, *args = (tmp_path / 'args').read_text().splitlines()
    assert Path(cwd) / args[args.index('-s') + 1] == source
    prefix = args[args.index('--prefix') + 1]
    if stage == 'astral':
        assert prefix == 'tmp.astral.dna.optimized' and args[args.index('--seed') + 1] == '12345'
        assert args[args.index('-te') + 1] == 'tmp.astral.dna.topology.nwk'
    else:
        assert prefix == 'iq2mc' and Path(cwd).parent == tmp_path and not Path(cwd).exists()
        assert Path(args[args.index('-te') + 1]) == Path(cwd) / 'iq2mc.scaled.constraint.nwk'


@pytest.mark.parametrize('kind,label', [('pep', 'protein'), ('dna', 'DNA')])
@pytest.mark.parametrize('corrupt', [True, False])
def test_astral_fallback_is_only_for_recoverable_optimization_failures(tmp_path, kind, label, corrupt):
    core = (ROOT / 'workflow/core/gg_genome_evolution_core.sh').read_text()
    start = core.index(f'task="ASTRAL of individual single-copy {label} trees"')
    end = core.index('species_tree_archive_directory ', start)
    genes = tmp_path / 'genes'
    genes.mkdir()
    tree = '((A,B),(C,D));\n'
    (genes / 'eligible.nwk').write_text(tree)
    alignment = tmp_path / 'concat.fa.gz'
    data = gzip.compress(b'>A\nACT\n>B\nAGT\n>C\nATT\n>D\nATG\n')
    script = r'''set -euo pipefail
gg_support_dir=$1
source "$gg_support_dir/gg_util.sh"
dir_tmp=$PWD
gg_workspace_dir=$PWD
gg_workspace_output_dir=$PWD
genome_evolution_provenance_dir=$PWD
artifact_legacy_policy=adopt
run_astral_pep=1 run_astral_dna=1
dir_single_copy_iqtree_pep=$PWD/genes dir_single_copy_iqtree_dna=$PWD/genes
dir_astral_pep=$PWD/results dir_astral_dna=$PWD/results
file_concat_pep=concat.fa.gz file_concat_cds=concat.fa.gz
protein_model=LG nucleotide_model=GTR astral_min_tips=4
species_tree_rooting_method=midpoint species_tree_rooting_value=''
species_tree_topology_constraint='' species_tree_iqtree_taxa=''
GG_TASK_CPUS=1
iqtree_full_mem_args=(-mem 1G)
species_tree_materialize_directory() { :; }
gg_step_start() { :; }
gg_step_skip() { echo skipped; }
if ! type mapfile >/dev/null 2>&1; then
  mapfile() { local line; while IFS= read -r line; do tree_files+=("$line"); done; }
fi
astral-hybrid() { cp "$2" "$4"; echo log >&2; }
python() {
  if [[ "$1" != -m ]]; then command python "$@"; return; fi
  if [[ "$3" == topology ]]; then cp "$5" "$7"; return; fi
  local tree=$5
  shift 5
  while (( $# )); do cp "$tree" "$3"; shift 3; done
}
# Bypass the python() stub for locks so the heartbeat's parent PID matches BASHPID.
gg_shared_lock_python() { type -P python; }
root_species_tree() { cp "$1" "$2"; }
Rscript() { local tree=${4#--infile=}; cp "$tree" "${tree%.nwk}.pdf"; }
render_astral_labels() { local tree; for tree in "$@"; do cp "$tree" "${tree%.nwk}.pdf"; done; }
transfer_deferred_astral_label_tree_roots() { :; }
nwkit() { cp "$3" "${!#}"; }
iqtree() {
  echo "$2" >> called
  while [[ $1 != --prefix ]]; do shift; done
  if [[ "$FAIL_IQTREE" == 1 ]]; then echo partial > "$2.treefile"; return 17; fi
  echo '((A:1,B:1):1,(C:1,D:1):1);' > "$2.treefile"
}
'''
    script += core[core.index('file_astral_tree_dna_q1='):core.index('file_concat_cds=')]
    script += core[core.index('save_astral_label_tree() {'):core.index('render_astral_labels() {')]
    script += core[core.index('count_newick_tips() {'):core.index('orthofinder_output_directory_cleanup() {')]

    def run():
        return subprocess.run(['bash', '-c', script + core[start:end], 'astral', str(SUPPORT)],
                              cwd=tmp_path, capture_output=True, text=True, timeout=30,
                              env=dict(os.environ, FAIL_IQTREE='0' if corrupt else '1'))

    output = tmp_path / 'results' / f'single_copy.astral.{kind}.optimized.nwk'
    manifest = tmp_path / f'species_tree.astral_{kind}.json'
    if corrupt:
        alignment.write_bytes(data + b'junk')
        for _ in range(2):
            result = run()
            assert 'kept=1, skipped=0' in result.stdout, result.stdout + result.stderr
            assert result.returncode == 2 and 'Invalid gzip alignment' in result.stderr
            assert alignment.read_bytes() == data + b'junk'
            assert not (tmp_path / 'called').exists()
            assert not output.parent.exists() and not manifest.exists()
            assert not list(tmp_path.glob('tmp.astral.*'))
    alignment.write_bytes(data)
    result = run()
    assert result.returncode == 0 and 'kept=1, skipped=0' in result.stdout, result.stdout + result.stderr
    assert alignment.read_bytes() == data
    assert not list(tmp_path.glob('tmp.astral.*'))
    assert (output.parent / f'single_copy.astral.{kind}.log').read_text() == 'log\n'
    assert (output.parent / f'single_copy.astral.{kind}.q1.nwk').read_text().strip() == tree.strip()
    assert (output.parent / 'README.txt').is_file()
    assert json.loads(manifest.read_text())['step'] == f'species_tree_astral_{kind}'
    if corrupt:
        assert output.read_text().strip() == '((A:1,B:1):1,(C:1,D:1):1);'
        assert output.with_suffix('.pdf').read_bytes() == output.read_bytes()
    else:
        assert 'Falling back to unoptimized ASTRAL' in result.stdout
        assert output.read_text().strip() == tree.strip()
    cached = run()
    assert cached.returncode == 0 and 'skipped' in cached.stdout, cached.stdout + cached.stderr
    assert (tmp_path / 'called').read_text().splitlines() == [alignment.name]


@pytest.mark.parametrize("mode", [
    "default", "disabled", "subset", "protein", "GTR+R5", "GTR+R6", "LG+R6", "GTR+G6", "LG+G4",
])
def test_model_shared_by_iqtree_generax_and_support_mapping(tmp_path, mode):
    protein = mode == "protein" or mode.startswith("LG+")
    expected = mode if "+" in mode else ("LG+R4" if protein else "GTR+R4")
    suffix = expected.split("+")[-1]
    entrypoint = (ROOT / "workflow/gg_gene_evolution_entrypoint.sh").read_text()
    model_setting = next(line for line in entrypoint.splitlines() if line.startswith("gene_tree_model="))
    if "+" in mode:
        model_setting = f"gene_tree_model={mode}"
    else:
        model_setting = "unset gene_tree_model\n" + model_setting
    core = (ROOT / "workflow/core/gg_gene_evolution_core.sh").read_text()
    model_check = core[core.index("gene_evolution_model_is_aa() {"):
                       core.index("write_species_trait_foreground_regex_table() {")]
    analysis_files = core[core.index('set_analysis_file() {'):core.index('set_default_analysis_files() {')]
    reconciliation = core[core.index('task="GeneRax"'):core.index('task="NWKIT reconciliation"')]
    # The eight synthetic CDS records use one-letter species names as gene IDs.
    fixture = ROOT / "workflow/tests/data/csubst_scan_inference"
    env = dict(os.environ, gg_support_dir=str(SUPPORT), gg_workspace_dir=str(tmp_path),
               dir_output_active=str(tmp_path), dir_tmp=str(tmp_path), species_tree_pruned=str(fixture / "tree.nwk"),
               file_og_trimmed_aln_analysis=str(fixture / "input.fa"), artifact_legacy_policy="rebuild")
    if protein:
        translated = tmp_path / "protein.fa"
        subprocess.run(["seqkit", "translate", str(fixture / "input.fa"), "-o", str(translated)], check=True)
        env["file_og_trimmed_aln_analysis"] = str(translated)
    if mode == "default":
        env["iqtree_followup_threads"] = "1"
    if mode == "disabled":
        env["iqtree_ufboot_reuse_model"] = "0"
    if mode == "subset":
        # A different alignment path after the optional extraction stage.
        (tmp_path / "extracted.fa").write_bytes((fixture / "input.fa").read_bytes())
    change = "file_og_trimmed_aln_analysis=extracted.fa" if mode == "subset" else ""
    script = '\n'.join([
        'source "$gg_support_dir/gg_util.sh"', PRELUDE, model_setting, model_check,
        "input_sequence_mode=protein" if protein else "input_sequence_mode=cds",
        """
mode_gene_evolution=query2family
query_blast_method=diamond
disable_flag_with_reason() { printf -v "$1" 0; }
apply_gene_evolution_input_sequence_mode
run_generax=1
generax_rec_model=UndatedDL
radte_initial_model=generax
tree_rooting_method=mad
iqtree_fast_mode_gt=2000
statistics_reuse_generax=0
file_og_iqtree_tree=initial.nwk
file_og_unrooted_tree_analysis=$file_og_iqtree_tree
species_tree_generax=species.nwk
file_og_generax_nwk=gene.nwk
file_og_generax_xml=gene.xml
file_og_generax_nhx=gene.nhx
file_og_iqtree_generax_ufboot=support.nwk
gg_species_name_from_path() { printf -v "$2" '%s' "$1"; }
gg_artifact_set_needs_update() { printf -v "$1" 1; }
""", analysis_files, stage_body("gene"), change, reconciliation,
        '[[ "$lca_input_rooted_tree" == "$file_og_generax_nhx" ]]',
        '[[ "$file_og_unrooted_tree_analysis" == "$file_og_iqtree_generax_ufboot" ]]',
    ])
    result = subprocess.run(["bash", "-s"], input=script, env=env, cwd=tmp_path,
                            capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, result.stdout + result.stderr
    assert f"subst_model = {expected}" in (tmp_path / "generax_families.txt").read_text().splitlines()
    assert f"-m {expected}" in (tmp_path / "OG0001.log").read_text()
    iq_file = tmp_path / "initial.nwk.model"
    assert iq_file.exists() == (mode != "disabled")
    gene_start = (tmp_path / "gene.nhx.model").read_text().strip()
    assert gene_start.startswith("LG+" + suffix + "{" if protein else "GTR{")
    assert ("}+F+" + suffix + "{" in gene_start) == (not protein)
    log = (tmp_path / "OG0001.generax_ufboot.unconstrained.log").read_text()
    contract = (tmp_path / "contract.txt").read_text()
    if mode == "default":
        assert "-T 1" in log and "--threads-max" not in log
        assert "followup_threads=1" in contract.splitlines()
    else:
        assert "-T AUTO --threads-max 1" in log and "followup_threads=" not in contract
    if mode not in ("disabled", "subset"):
        iq_start = iq_file.read_text().strip()
        assert iq_start.startswith("LG+" + suffix + "{" if protein else "GTR{")
        assert ("}+F+" + suffix + "{" in iq_start) == (not protein)
        assert f"-m {iq_start} -optfromgiven" in log
        assert f"optfromgiven={iq_start}" in contract
        report = (tmp_path / "OG0001.generax_ufboot.unconstrained.iqtree").read_text()
        n_params = 13 + (0 if protein else 8) + (1 if suffix[0] == "G" else 2 * int(suffix[1:]) - 2)
        assert f"Number of free parameters (#branches + #model parameters): {n_params}" in report
    else:
        assert "-m GTR+R4" in log and "-optfromgiven" not in log
        assert "optfromgiven=" not in contract
    assert (tmp_path / "support.nwk").stat().st_size > 0


@pytest.mark.parametrize("retry", ["matching", "gzip_rewrap", "input_changed", "options_changed", "binary_changed",
                                   "truncated", "finished"])
def test_large_search_only_resumes_an_intact_matching_native_checkpoint(tmp_path, retry):
    fake_iqtree = tmp_path / "iqtree"
    fake_iqtree.write_text("""#!/bin/sh
set -eu
test -s alignment.fa
if [ -f search.ckp.gz ]; then
  printf resumed > search.treefile
else
  printf fresh > search.treefile
fi
""")
    fake_iqtree.chmod(0o700)
    first_input = tmp_path / "first.fa"
    retry_input = tmp_path / "retry.fa"
    first_input.write_text(">one\nACGT\n")
    retry_input.write_text(">one\nACGA\n" if retry == "input_changed" else first_input.read_text())
    if retry == "gzip_rewrap":
        retry_input = tmp_path / "retry.fa.gz"
        retry_input.write_bytes(gzip.compress(b">one\nAC\nGT\n"))
    state = tmp_path / "output" / "tmp" / "0_OG0001" / "iqtree"
    options = ["-m", "LG", "--fast"]

    def search(path):
        return subprocess.run([sys.executable, str(SUPPORT / "resume_iqtree_search.py"),
                               "--state", str(state), "--alignment", str(path),
                               "--executable", str(fake_iqtree), "--", *options],
                              capture_output=True, text=True, check=True)

    search(first_input)
    (state / "complete.json").unlink()
    checkpoint = gzip.compress(b"--- # IQ-TREE Checkpoint ver >= 1.6\nfinished: "
                               + (b"true\n" if retry == "finished" else b"false\n"))
    (state / "search.ckp.gz").write_bytes(checkpoint[:-3] if retry == "truncated" else checkpoint)
    if retry == "options_changed":
        options += ["--seed", "22"]
    if retry == "binary_changed":
        with fake_iqtree.open("a") as stream:
            stream.write("# changed executable\n")
    search(retry_input)
    expected = "resumed" if retry in {"matching", "gzip_rewrap"} else "fresh"
    assert (state / "search.treefile").read_text() == expected
    assert "interrupted publication" in search(retry_input).stdout
    assert (state / "search.treefile").read_text() == expected


def test_summary_contract_invalidates_older_statistics(tmp_path):
    output_dir = tmp_path / 'output'
    branch = output_dir / 'stat_branch' / 'OG0001_stat.branch.tsv'
    summary = output_dir / 'stat_tree' / 'OG0001_stat.tree.tsv'
    for path in (branch, summary):
        path.parent.mkdir(parents=True)
        path.write_text('preserve prior statistics\n')
    core = (ROOT / 'workflow/core/gg_gene_evolution_core.sh').read_text()
    start = core.index('summary_provenance_args=(')
    end = core.index('disable_if_no_input_file "run_summary"', start)
    env = dict(os.environ, dir_output_active=str(output_dir), gg_workspace_dir=str(tmp_path),
        dir_tmp=str(tmp_path), file_og_stat_branch=str(branch), file_og_stat_tree=str(summary),
        file_og_stat_species_branch=str(output_dir / 'stat_species_branch' / 'OG0001_stat.species_branch.tsv'),
        file_og_reconciliation_events=str(output_dir / 'reconciliation_events' / 'OG0001_reconciliation.json'),
        gg_support_dir=str(SUPPORT),
        file_og_summary_provenance=str(output_dir / 'artifact_provenance' / 'OG0001.summary_statistics.json'),
        treevis_clade_ortholog_prefix='singlecopy', mode_gene_evolution='orthogroup', treevis_query_marker='0',
        query_blast_coverage='0.5', artifact_legacy_policy='adopt')
    completed = subprocess.run(['bash', '-c', PRELUDE + 'summary_input_files=()\n' + core[start:end]],
                               env=env, cwd=tmp_path, capture_output=True, text=True)
    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert (tmp_path / 'legacy-policy.txt').read_text().strip() == 'rebuild'
    assert_contract_requires_regeneration(tmp_path, 'sister_semantics=unique_or_sentinel')
    assert_contract_requires_regeneration(
        tmp_path, f'orthogroup_statistics_script={SUPPORT / "orthogroup_statistics.py"}'
    )
    assert branch.read_text() == summary.read_text() == 'preserve prior statistics\n'


def test_checkpoint_reuses_only_matching_tree_and_fitted_report(tmp_path):
    executable = tmp_path / "iqtree"
    executable.write_text("#!/bin/sh\necho '(A,B,C);' > search.treefile\necho model > search.iqtree\n")
    executable.chmod(0o700)
    alignment = tmp_path / "seq.fa"
    alignment.write_text(">A\nACT\n>B\nGCT\n>C\nTCT\n")
    state = tmp_path / "checkpoint"
    cmd = [sys.executable, str(SUPPORT / "resume_iqtree_search.py"), "--state", str(state),
           "--alignment", str(alignment), "--executable", str(executable), "--require-report",
           "--", "-m", "GTR+R4", "--fast"]
    subprocess.run(cmd, check=True)
    assert "interrupted publication" in subprocess.check_output(cmd, text=True)
    report = state / "search.iqtree"
    report.write_text("different model\n")
    assert "interrupted publication" not in subprocess.check_output(cmd, text=True)
    assert report.read_text().strip() == "model"
    report.unlink()
    subprocess.run(cmd, check=True)
    assert report.read_text().strip() == "model"


def test_generax_start_uses_latest_step_and_pairs_rates_with_weights(tmp_path):
    for step in (9, 10):
        directory = tmp_path / f"gene_optimization_{step}/checkpoints"
        directory.mkdir(parents=True)
        (directory / "family_1").write_text(
            "(A,B,C);\nGTR{" + str(step) + "/2/3/4/5/1}+FU{0.1/0.2/0.3/0.4}"
            "+R4{0.1/0.3/1/3}{0.4/0.3/0.2/0.1}\n"
        )
    args = [sys.executable, str(SUPPORT / "sequence_model_start.py"), "--model", "GTR+R4", "generax", str(tmp_path)]
    assert subprocess.check_output(args, text=True).strip() == (
        "GTR{10,2,3,4,5,1}+F+R4{0.4,0.1,0.3,0.3,0.2,1,0.1,3}"
    )
    (directory / "family_1").write_text("(A,B,C);\nGTR+G4\n")
    assert subprocess.run(args, capture_output=True).returncode != 0


def test_iqtree_start_rejects_unrelated_or_incomplete_report(tmp_path):
    path = tmp_path / "test.iqtree"
    cmd = [sys.executable, str(SUPPORT / "sequence_model_start.py"), "--model", "GTR+R4", "iqtree", str(path)]
    for model in ("LG+G4", "GTR{1,2,3,4,5}+R2{0.5,0.3,0.5,1.7}", "GTR{1,2,3,4,5}+R4{1,2}"):
        path.write_text(f'--alisim simulated_MSA -m "{model}"\n')
        assert subprocess.run(cmd, capture_output=True).returncode != 0


def test_cached_cds_initial_model_is_bound_to_published_tree(tmp_path):
    alignment = tmp_path / "input.fa"
    write_alignment(alignment, "dna", 6)
    root = tmp_path / "output"
    tree = root / "iqtree_tree/OG0001_iqtree.nwk"
    tree.parent.mkdir(parents=True)
    tree.write_text("((A,B),(C,D),(E,F));\n")
    seed = "GTR{1,2,1,1,3}+F+R4{0.2,0.1,0.3,0.6,0.3,1,0.2,2.5}"
    model = tree.with_suffix(".nwk.model")
    model.write_text(seed + "\n")
    env = dict(os.environ, gg_support_dir=str(SUPPORT), gg_workspace_dir=str(tmp_path),
               dir_output_active=str(root), dir_tmp=str(tmp_path), artifact_legacy_policy="rebuild",
               file_og_trimmed_aln_analysis=str(alignment), file_og_iqtree_tree=str(tree))
    prelude = PRELUDE + """
input_sequence_mode=cds
gene_tree_model=GTR+R4
tree_fit_model=$gene_tree_model
run_generax=0
run_tree_dating=1
iqtree_fast_mode_gt=2000
gg_artifact_prepare_stage() {
  printf -v "$1" 0
  printf '%s\\n' "${@:3}" > contract.txt
}
"""
    cmd = prelude + stage_body("gene") + '\nprintf "%s" "$iqtree_start_model"'
    assert subprocess.check_output(["bash", "-c", cmd], cwd=tmp_path, env=env, text=True) == seed
    arguments = (tmp_path / "contract.txt").read_text().splitlines()
    assert f"fitted_model={model}" in arguments
    provenance = [sys.executable, str(SUPPORT / "artifact_provenance.py")]
    subprocess.run([*provenance, "record", *arguments], cwd=tmp_path, check=True)
    check = [*provenance, "needs-run", *arguments]
    assert subprocess.run(check, cwd=tmp_path).returncode == 1
    model.write_text(seed.replace("1,2,1", "1,4,1") + "\n")
    assert subprocess.run(check, cwd=tmp_path).returncode == 3


def test_gamma_checkpoint_requires_same_mixture_and_category_count(tmp_path):
    directory = tmp_path / "gene_optimization_1/checkpoints"
    directory.mkdir(parents=True)
    path = directory / "family_1"
    args = [sys.executable, str(SUPPORT / "sequence_model_start.py"),
            "--model", "LG+G6", "generax", str(tmp_path)]
    path.write_text("(A,B,C);\nLG+G6m{0.88}\n")
    assert subprocess.check_output(args, text=True).strip() == "LG+G6{0.88}"
    for wrong in ("LG+G4m{0.88}", "LG+G6m{-1}", "LG+G6a{0.88}", "LG+R6{1/2/3/4/5/6}{1/1/1/1/1/1}"):
        path.write_text(f"(A,B,C);\n{wrong}\n")
        assert subprocess.run(args, capture_output=True).returncode != 0


def test_iqtree_empirical_frequencies_are_recomputed_for_a_matching_model(tmp_path):
    path = tmp_path / "test.iqtree"
    path.write_text('--alisim simulated_MSA -m "GTR{1,2,3,4,5}+F{0.1,0.2,0.3,0.4}+G6{0.8}"\n')
    for model in ("GTR+F+G6", "GTR+G6"):
        args = [sys.executable, str(SUPPORT / "sequence_model_start.py"),
                "--model", model, "iqtree", str(path)]
        assert subprocess.check_output(args, text=True).strip() == "GTR{1,2,3,4,5}+F+G6{0.8}"

@pytest.mark.parametrize("threads", ["0", "-1", "two", "2"])
def test_initial_search_rejects_invalid_or_over_budget_threads(tmp_path, threads):
    env = dict(os.environ, dir_output_active=str(tmp_path), gg_workspace_dir=str(tmp_path),
               file_og_trimmed_aln_analysis="input.fa", file_og_iqtree_tree="output.nwk",
               run_generax="0", iqtree_fast_mode_gt="2000", iqtree_search_threads=threads)
    result = subprocess.run(["bash", "-c", PRELUDE + stage_body("gene")], env=env,
                            cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode and "iqtree_search_threads must be" in result.stderr


@pytest.mark.parametrize("threads", ["0", "-1", "two", "2"])
def test_followup_rejects_invalid_or_over_budget_threads(threads):
    core = (ROOT / "workflow/core/gg_gene_evolution_core.sh").read_text()
    start = core.index("iqtree_followup_args=(-T AUTO")
    end = core.index("generax_ufboot_needs_update=0", start)
    result = subprocess.run(
        ["bash", "-c", core[start:end]],
        env=dict(os.environ, GG_TASK_CPUS="1", iqtree_followup_threads=threads),
        capture_output=True, text=True,
    )
    assert result.returncode and "iqtree_followup_threads must be" in result.stderr


def test_missing_fitted_model_reader_stops_before_iqtree(tmp_path):
    package = tmp_path / "nwkit"
    package.mkdir()
    (package / "__init__.py").touch()
    script = PRELUDE + """
run_generax=1
tree_fit_model=LG+R4
iqtree_fast_mode_gt=2000
iqtree() { touch search_started; exit 1; }
""" + stage_body("gene")
    env = dict(os.environ, PYTHONPATH=str(tmp_path), gg_support_dir=str(SUPPORT),
               gg_workspace_dir=str(tmp_path), dir_output_active=str(tmp_path), dir_tmp=str(tmp_path),
               file_og_trimmed_aln_analysis="input.fa", file_og_iqtree_tree="initial.nwk")
    write_alignment(tmp_path / "input.fa", "gene", 6)
    result = subprocess.run(["bash", "-c", script], cwd=tmp_path, env=env, capture_output=True, text=True)
    assert result.returncode != 0
    assert "nwkit.radte_initial.parse_initial_model" in result.stderr
    assert not (tmp_path / "search_started").exists()
