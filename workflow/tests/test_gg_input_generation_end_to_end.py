import csv
import gzip
import hashlib
import json
import os
import sqlite3
import subprocess
import sys
import textwrap
from pathlib import Path

import pytest
from openpyxl import Workbook

REPO_ROOT = Path(__file__).resolve().parents[2]
CORE_PATH = REPO_ROOT / "workflow" / "core" / "gg_input_generation_core.sh"


def _write_text(path: Path, text: str, mode: int = 0o644) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    path.chmod(mode)


def _write_direct_species_fixture(root: Path) -> Path:
    input_dir = root / "raw_valid" / "Direct" / "species_wise_original"
    for species in ("Arabidopsis_thaliana", "Oryza_sativa"):
        species_dir = input_dir / species
        species_dir.mkdir(parents=True, exist_ok=True)
        _write_text(species_dir / f"{species}.cds.fa", ">gene1\nATGAAATTT\n")
        _write_text(
            species_dir / f"{species}.gff",
            "\n".join(
                [
                    "##gff-version 3",
                    "chr1\tsrc\tgene\t1\t9\t.\t+\t.\tID=gene1",
                    "chr1\tsrc\tmRNA\t1\t9\t.\t+\t.\tID=gene1.t1;Parent=gene1",
                    "chr1\tsrc\tCDS\t1\t9\t.\t+\t0\tID=gene1.t1.CDS1;Parent=gene1.t1",
                    "",
                ]
            ),
        )
        _write_text(species_dir / f"{species}.genome.fa", ">chr1\nATGAAATTT\n")
    return input_dir


def _to_file_url(path: Path) -> str:
    return path.resolve().as_uri()


def _write_default_download_manifest(workspace: Path, input_dir: Path) -> Path:
    manifest_path = workspace / "input" / "input_generation" / "download_plan.xlsx"
    manifest_path.parent.mkdir(parents=True, exist_ok=True)

    workbook = Workbook()
    sheet = workbook.active
    sheet.title = "download_plan"
    headers = (
        "provider",
        "id",
        "species_key",
        "cds_url",
        "gff_url",
        "genome_url",
        "cds_filename",
        "gff_filename",
        "genome_filename",
    )
    sheet.append(list(headers))
    for species in ("Arabidopsis_thaliana", "Oryza_sativa"):
        species_dir = input_dir / species
        sheet.append(
            [
                "direct",
                f"{species.lower()}_direct",
                species,
                _to_file_url(species_dir / f"{species}.cds.fa"),
                _to_file_url(species_dir / f"{species}.gff"),
                _to_file_url(species_dir / f"{species}.genome.fa"),
                f"{species}.direct.cds.fa",
                f"{species}.direct.gff",
                f"{species}.direct.genome.fa",
            ]
        )
    workbook.save(manifest_path)
    workbook.close()
    return manifest_path


def _write_tsv_download_manifest(workspace: Path, input_dir: Path, name: str = "download_plan_v64.tsv") -> Path:
    manifest_path = workspace / "input" / "input_generation" / name
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = (
        "provider",
        "id",
        "species_key",
        "cds_url",
        "gff_url",
        "genome_url",
        "cds_filename",
        "gff_filename",
        "genome_filename",
    )
    with manifest_path.open("wt", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for species in ("Arabidopsis_thaliana", "Oryza_sativa"):
            species_dir = input_dir / species
            writer.writerow(
                {
                    "provider": "direct",
                    "id": f"{species.lower()}_direct",
                    "species_key": species,
                    "cds_url": _to_file_url(species_dir / f"{species}.cds.fa"),
                    "gff_url": _to_file_url(species_dir / f"{species}.gff"),
                    "genome_url": _to_file_url(species_dir / f"{species}.genome.fa"),
                    "cds_filename": f"{species}.direct.cds.fa",
                    "gff_filename": f"{species}.direct.gff",
                    "genome_filename": f"{species}.direct.genome.fa",
                }
            )
    return manifest_path


def _write_minimal_ete_taxonomy_db(workspace: Path) -> None:
    db_path = workspace / "downloads" / "ete_taxonomy" / "taxa.sqlite"
    db_path.parent.mkdir(parents=True, exist_ok=True)
    with sqlite3.connect(db_path) as conn:
        cur = conn.cursor()
        cur.execute("CREATE TABLE species (taxid INTEGER PRIMARY KEY, spname TEXT, common TEXT, rank TEXT, track TEXT)")
        cur.execute("CREATE TABLE synonym (taxid INTEGER, spname TEXT, common TEXT)")
        cur.executemany(
            "INSERT INTO species (taxid, spname, common, rank, track) VALUES (?, ?, ?, ?, ?)",
            [
                (1, "root", "", "no rank", "1"),
                (33090, "Viridiplantae", "", "kingdom", "33090,1"),
                (3701, "Arabidopsis", "", "genus", "3701,33090,1"),
                (4527, "Oryza", "", "genus", "4527,33090,1"),
                (3702, "Arabidopsis thaliana", "", "species", "3702,3701,33090,1"),
                (4530, "Oryza sativa", "", "species", "4530,4527,33090,1"),
            ],
        )
        cur.executemany(
            "INSERT INTO synonym (taxid, spname, common) VALUES (?, ?, ?)",
            [
                (3702, "Arabidopsis_thaliana", ""),
                (4530, "Oryza_sativa", ""),
            ],
        )
        conn.commit()


def _write_runtime_busco_dataset(workspace: Path, lineage: str = "eukaryota_odb12") -> None:
    lineage_dir = workspace / "downloads" / "busco_downloads" / "lineages" / lineage
    lineage_dir.mkdir(parents=True, exist_ok=True)
    _write_text(lineage_dir / "dataset.cfg", "name=test\n")
    _write_text(lineage_dir / ".download.ready", "ready\n")


def _install_fake_toolchain(root: Path) -> Path:
    bin_dir = root / "fake_bin"
    bin_dir.mkdir(parents=True, exist_ok=True)
    _write_text(
        bin_dir / "conda",
        textwrap.dedent(
            """\
            #!/usr/bin/env bash
            set -euo pipefail
            if [[ $# -ge 2 && "$1" == "shell.bash" && "$2" == "hook" ]]; then
              cat <<'EOF'
            conda() {
              return 0
            }
            EOF
              exit 0
            fi
            exit 0
            """
        ),
        mode=0o755,
    )
    _write_text(
        bin_dir / "micromamba",
        textwrap.dedent(
            """\
            #!/usr/bin/env bash
            set -euo pipefail
            if [[ ${1:-} == shell && ${2:-} == hook && ${3:-} == --shell && ${4:-} == bash ]]; then
              cat <<'EOF'
            conda() {
              return 0
            }
            EOF
              exit 0
            fi
            exit 0
            """
        ),
        mode=0o755,
    )
    _write_text(
        bin_dir / "seqkit",
        textwrap.dedent(
            """\
            #!/usr/bin/env python3
            import gzip
            import io
            import sys

            def read_text(path):
                if path == "-":
                    return sys.stdin.read()
                opener = gzip.open if path.endswith(".gz") else open
                with opener(path, "rt", encoding="utf-8") as src:
                    return src.read()

            def iter_fasta_records(text):
                header = None
                seq_parts = []
                for raw_line in io.StringIO(text):
                    line = raw_line.strip()
                    if not line:
                        continue
                    if line.startswith(">"):
                        if header is not None:
                            yield header, "".join(seq_parts)
                        header = line[1:].strip()
                        seq_parts = []
                    else:
                        seq_parts.append(line)
                if header is not None:
                    yield header, "".join(seq_parts)

            args = sys.argv[1:]
            if not args:
                raise SystemExit("Unsupported seqkit invocation:")

            subcommand = args[0]
            input_path = ""
            output_path = ""
            name_only = False
            i = 1
            while i < len(args):
                arg = args[i]
                if arg == "--threads":
                    i += 2
                elif arg in ("--out-file", "-o"):
                    output_path = args[i + 1]
                    i += 2
                elif arg == "--name":
                    name_only = True
                    i += 1
                elif arg in ("--length", "--gc", "--gc-skew", "--header-line", "--only-id"):
                    i += 1
                elif arg == "-":
                    input_path = arg
                    i += 1
                elif arg.startswith("-"):
                    raise SystemExit(f"Unsupported seqkit flag: {arg}")
                else:
                    input_path = arg
                    i += 1

            if subcommand == "seq":
                content = read_text(input_path) if input_path else sys.stdin.read()
                if name_only:
                    content = "".join(f"{header.split()[0]}\\n" for header, _sequence in iter_fasta_records(content))
                if output_path:
                    opener = gzip.open if output_path.endswith(".gz") else open
                    with opener(output_path, "wt", encoding="utf-8") as dst:
                        dst.write(content)
                else:
                    sys.stdout.write(content)
            elif subcommand == "fx2tab":
                content = read_text(input_path) if input_path else sys.stdin.read()
                rows = ["#id\\tname\\tlength\\tGC\\tGC.Skew"]
                for header, sequence in iter_fasta_records(content):
                    seq_id = header.split()[0]
                    length = len(sequence)
                    gc_count = sum(1 for base in sequence.upper() if base in ("G", "C"))
                    g_count = sequence.upper().count("G")
                    c_count = sequence.upper().count("C")
                    gc_percent = 0.0 if length == 0 else (gc_count / length) * 100.0
                    gc_skew = 0.0 if (g_count + c_count) == 0 else (g_count - c_count) / (g_count + c_count)
                    rows.append(f"{seq_id}\\t{seq_id}\\t{length}\\t{gc_percent:.1f}\\t{gc_skew:.3f}")
                sys.stdout.write("\\n".join(rows) + "\\n")
            else:
                raise SystemExit(f"Unsupported seqkit invocation: {' '.join(sys.argv[1:])}")
            """
        ),
        mode=0o755,
    )
    _write_text(
        bin_dir / "hmmsearch",
        textwrap.dedent(
            """\
            #!/usr/bin/env bash
            set -euo pipefail

            if [[ $# -gt 0 ]]; then
              last_arg="${!#}"
              [[ -e "${last_arg}" ]]
            fi
            """
        ),
        mode=0o755,
    )
    _write_text(
        bin_dir / "busco",
        textwrap.dedent(
            """\
            #!/usr/bin/env python3
            import os
            import sys
            from pathlib import Path

            def parse(flag, default=""):
                if flag in sys.argv:
                    idx = sys.argv.index(flag)
                    if idx + 1 < len(sys.argv):
                        return sys.argv[idx + 1]
                return default

            if "--download" in sys.argv:
                lineage = parse("--download")
                download_path = parse("--download_path")
                target = (Path(download_path) if download_path else Path("busco_downloads")) / "lineages" / lineage
                target.mkdir(parents=True, exist_ok=True)
                (target / "dataset.cfg").write_text("name=test\\n", encoding="utf-8")
                raise SystemExit(0)

            lineage_path = Path(parse("--lineage_dataset"))
            lineage = lineage_path.name if str(lineage_path) else "unknown_odb12"
            outdir = Path(parse("--out", "busco_tmp"))
            if os.environ.get("BUSCO_STUB_STRIP_ABSOLUTE_OUT") == "1" and outdir.is_absolute():
                outdir = Path(str(outdir).lstrip("/"))
            layout = os.environ.get("BUSCO_STUB_LAYOUT", "nested")
            result_dir = outdir if layout == "flat" else outdir / f"run_{lineage}"
            result_dir.mkdir(parents=True, exist_ok=True)
            infile = Path(parse("--in"))
            header = "unknown_gene"
            if infile.exists():
                import gzip
                opener = gzip.open if infile.suffix == ".gz" else open
                with opener(infile, "rt", encoding="utf-8") as handle:
                    for line in handle:
                        if line.startswith(">"):
                            header = line[1:].strip().split()[0]
                            break
            (result_dir / "full_table.tsv").write_text(
                "# BUSCO version is: fixture\\n"
                f"BUSCO1\\tComplete\\t{header}\\t1\\t100\\thttps://example.org/BUSCO1\\tfixture description\\n",
                encoding="utf-8",
            )
            proteins_dir = result_dir / "busco_sequences" / "single_copy_busco_sequences"
            proteins_dir.mkdir(parents=True, exist_ok=True)
            (proteins_dir / "BUSCO1.faa").write_text(f">{header}\\nMKKKKKKKKKKKKKKKKKKK\\n")
            (result_dir / "short_summary.txt").write_text(
                "# BUSCO version is: fixture\\n"
                f"# The lineage dataset is: {lineage} (Creation date: 2026-01-01)\\n"
                f"# BUSCO was run in mode: {parse('--mode', 'transcriptome')}\\n"
                "C:100.0%[S:100.0%,D:0.0%],F:0.0%,M:0.0%,n:1\\n",
                encoding="utf-8",
            )
            raise SystemExit(0)
            """
        ),
        mode=0o755,
    )
    _write_text(
        bin_dir / "Rscript",
        textwrap.dedent(
            """\
            #!/usr/bin/env python3
            import sys
            from pathlib import Path

            def parse(flag, default=""):
                for arg in sys.argv[1:]:
                    if arg.startswith(flag + "="):
                        return arg.split("=", 1)[1]
                return default

            outdir = Path.cwd()
            busco_dir = Path(parse("--dir_species_cds_busco"))
            fx2tab_dir = Path(parse("--dir_species_cds_fx2tab"))
            species = []
            if busco_dir.exists():
                for path in sorted(busco_dir.glob("*.busco.full.tsv")):
                    species.append(path.name.replace(".busco.full.tsv", ""))

            (outdir / "annotation_summary.tsv").write_text(
                "Species\\tbusco_cds_summary\\n"
                + "\\n".join(f"{sp}\\tC:100.0%[S:100.0%,D:0.0%],F:0.0%,M:0.0%,n:1" for sp in species)
                + ("\\n" if species else ""),
                encoding="utf-8",
            )
            (outdir / "busco_cds.pdf").write_text("fake pdf\\n", encoding="utf-8")
            (outdir / "busco_cds.svg").write_text("<svg/>\\n", encoding="utf-8")
            if fx2tab_dir.exists() and any(fx2tab_dir.glob("*_fx2tab_cds.tsv")):
                (outdir / "fx2tab_cds.pdf").write_text("fake pdf\\n", encoding="utf-8")
                (outdir / "fx2tab_cds.svg").write_text("<svg/>\\n", encoding="utf-8")
            raise SystemExit(0)
            """
        ),
        mode=0o755,
    )
    return bin_dir


def _core_env(
    workspace: Path, input_dir: Path | None, fake_bin: Path, mode: str, task_id: int | None = None,
    require_genome: bool = False, require_cds: bool = False, require_gff: bool = False,
) -> dict[str, str]:
    env = {
        "HOME": os.environ["HOME"],
        "PATH": os.pathsep.join(
            [str(fake_bin), str(Path(sys.executable).parent), "/usr/bin", "/bin", "/usr/sbin", "/sbin"]
        ),
        "TMPDIR": str(workspace / "tmp_runtime"),
        "GG_COMMON_TMP_ROOT": "workspace",
        "GG_TASK_CPUS": "1",
        # The fixture launches direct core children, so keep native libraries
        # within its one-CPU budget even on large SIF hosts or shared CI VMs.
        "OMP_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
        "NUMEXPR_NUM_THREADS": "1",
        "VECLIB_MAXIMUM_THREADS": "1",
        "BLIS_NUM_THREADS": "1",
        "gg_workspace_dir": str(workspace),
        "provider": "direct",
        "input_dir": str(input_dir) if input_dir is not None else "",
        "input_generation_mode": mode,
        "run_format_inputs": "1",
        "require_genome": "1" if require_genome else "0",
        "require_cds": "1" if require_cds else "0",
        "require_gff": "1" if require_gff else "0",
        "run_validate_inputs": "1",
        "run_cds_fx2tab": "1",
        "run_species_busco": "1",
        "run_multispecies_summary": "1",
        "run_species_taxonomy": "0",
        "run_generate_species_trait": "0",
        "busco_lineage": "eukaryota_odb12",
        "trait_profile": "none",
        "strict": "0",
        "overwrite": "1",
        "download_only": "0",
        "dry_run": "0",
        "download_timeout": "120",
        "download_manifest": "",
        "download_dir": "",
        "summary_output": "",
        "auth_bearer_token_env": "",
        "http_header": "",
        "species_cds_dir": "",
        "species_cds_fx2tab_dir": "",
        "species_busco_full_dir": "",
        "species_busco_short_dir": "",
        "species_gff_dir": "",
        "species_genome_dir": "",
        "species_summary_output": "",
        "resolved_manifest_output": "",
        "species_trait_output": "",
        "task_plan_output": "",
        "trait_plan": "",
        "trait_database_sources": "",
        "trait_download_dir": "",
        "trait_download_timeout": "120",
        "trait_species_source": "download_manifest",
        "trait_databases": "auto",
    }
    # Parent plans and child workers must use the same explicitly selected
    # Python dependencies, including separately qualified runtime extensions.
    if "PYTHONPATH" in os.environ:
        env["PYTHONPATH"] = os.environ["PYTHONPATH"]
    if task_id is not None:
        env["GG_ARRAY_TASK_ID"] = str(task_id)
    return env


@pytest.mark.parametrize("selected", [False, True])
def test_core_env_keeps_explicit_dependency_selection(tmp_path, monkeypatch, selected):
    extension = tmp_path / "extension"
    extension.mkdir()
    (extension / "gg_fixture_dependency.py").write_text("VALUE = 'frozen'\n")
    monkeypatch.delenv("PYTHONPATH", raising=False)
    if selected:
        monkeypatch.setenv("PYTHONPATH", str(extension))
    env = _core_env(tmp_path, None, tmp_path / "fake", "single")
    code = ("import importlib.util; "
            "spec = importlib.util.find_spec('gg_fixture_dependency'); "
            "print('base' if spec is None else 'frozen')")
    result = subprocess.run([sys.executable, "-c", code], cwd=tmp_path,
                            env=env, capture_output=True, text=True, check=True)
    assert result.stdout.strip() == ("frozen" if selected else "base")


def test_core_env_keeps_native_threads_within_fixture_cpu_budget(tmp_path, monkeypatch):
    keys = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS")
    for key in keys:
        monkeypatch.setenv(key, "64")
    env = _core_env(tmp_path, None, tmp_path / "fake", "array_prepare")
    assert env["GG_TASK_CPUS"] == "1"
    assert all(env[key] == "1" for key in keys)


def _run_core(
    workspace: Path, input_dir: Path | None, fake_bin: Path, mode: str, task_id: int | None = None,
    require_genome: bool = False, require_cds: bool = False, require_gff: bool = False,
) -> subprocess.CompletedProcess[str]:
    env = _core_env(workspace=workspace, input_dir=input_dir, fake_bin=fake_bin, mode=mode,
                    task_id=task_id, require_genome=require_genome,
                    require_cds=require_cds, require_gff=require_gff)
    completed = subprocess.run(
        ["bash", str(CORE_PATH)],
        cwd=REPO_ROOT,
        env=env,
        capture_output=True,
        text=True,
        timeout=180,
        check=False,
    )
    assert completed.returncode == 0, completed.stdout + "\n" + completed.stderr
    return completed


def _run_core_async(
    workspace: Path, input_dir: Path | None, fake_bin: Path, mode: str, task_id: int,
    require_genome: bool = False, require_cds: bool = False, require_gff: bool = False,
) -> subprocess.Popen[str]:
    return subprocess.Popen(
        ["bash", str(CORE_PATH)],
        cwd=REPO_ROOT,
        env=_core_env(workspace=workspace, input_dir=input_dir, fake_bin=fake_bin, mode=mode,
                      task_id=task_id, require_genome=require_genome,
                      require_cds=require_cds, require_gff=require_gff),
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )


def _read_tsv_rows(path: Path) -> list[dict[str, str]]:
    with path.open("rt", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _assert_expected_outputs(output_root: Path, expected_last_mode: str) -> None:
    summary_dir = output_root / "annotation_summary"
    summary = summary_dir / "annotation_summary.tsv"
    full_dir = output_root / "species_cds_busco_full"
    fx2tab_dir = output_root / "species_cds_fx2tab"
    short_dir = output_root / "species_cds_busco_short"
    runs_path = output_root / "gg_input_generation_runs.tsv"

    assert (output_root / "species_cds" / "Arabidopsis_thaliana_cds.fa.gz").exists()
    assert (output_root / "species_cds" / "Oryza_sativa_cds.fa.gz").exists()
    assert (output_root / "species_gff" / "Arabidopsis_thaliana_gff.gff.gz").exists()
    assert (output_root / "species_gff" / "Oryza_sativa_gff.gff.gz").exists()
    assert (output_root / "species_genome" / "Arabidopsis_thaliana_genome.fa.gz").exists()
    assert (output_root / "species_genome" / "Oryza_sativa_genome.fa.gz").exists()
    assert (full_dir / "Arabidopsis_thaliana.busco.full.tsv").exists()
    assert (full_dir / "Oryza_sativa.busco.full.tsv").exists()
    assert (fx2tab_dir / "Arabidopsis_thaliana_fx2tab_cds.tsv").exists()
    assert (fx2tab_dir / "Oryza_sativa_fx2tab_cds.tsv").exists()
    assert (short_dir / "Arabidopsis_thaliana.busco.short.txt").exists()
    assert (short_dir / "Oryza_sativa.busco.short.txt").exists()

    arabidopsis_busco = (full_dir / "Arabidopsis_thaliana.busco.full.tsv").read_text(encoding="utf-8")
    oryza_busco = (full_dir / "Oryza_sativa.busco.full.tsv").read_text(encoding="utf-8")
    assert "Arabidopsis_thaliana_gene1" in arabidopsis_busco
    assert "Oryza_sativa_gene1" in oryza_busco

    assert (summary_dir / "busco_cds.pdf").exists()
    assert (summary_dir / "busco_cds.svg").exists()
    assert (summary_dir / "fx2tab_cds.pdf").exists()
    assert (summary_dir / "fx2tab_cds.svg").exists()
    summary_text = summary.read_text(encoding="utf-8")
    assert "Arabidopsis_thaliana" in summary_text
    assert "Oryza_sativa" in summary_text

    runs = _read_tsv_rows(runs_path)
    assert runs[-1]["input_generation_mode"] == expected_last_mode
    assert runs[-1]["stage_cds_fx2tab_status"] == "ok"
    assert runs[-1]["stage_species_busco_status"] == "ok"
    assert runs[-1]["stage_multispecies_summary_status"] == "ok"
    assert runs[-1]["num_species_cds_fx2tab"] == "2"
    assert runs[-1]["num_species_busco_full"] == "2"
    assert runs[-1]["num_species_busco_short"] == "2"


def test_gg_input_generation_single_mode_end_to_end(tmp_path: Path):
    input_dir = _write_direct_species_fixture(tmp_path)
    workspace = tmp_path / "single_workspace"
    _write_minimal_ete_taxonomy_db(workspace)
    _write_runtime_busco_dataset(workspace)
    fake_bin = _install_fake_toolchain(tmp_path)

    _run_core(workspace=workspace, input_dir=input_dir, fake_bin=fake_bin, mode="single")

    _assert_expected_outputs(workspace / "output" / "input_generation", expected_last_mode="single")


def test_gg_input_generation_single_mode_accepts_flat_busco_v6_layout(tmp_path: Path):
    input_dir = _write_direct_species_fixture(tmp_path)
    workspace = tmp_path / "single_flat_busco_workspace"
    _write_minimal_ete_taxonomy_db(workspace)
    _write_runtime_busco_dataset(workspace)
    fake_bin = _install_fake_toolchain(tmp_path)

    env = _core_env(workspace=workspace, input_dir=input_dir, fake_bin=fake_bin, mode="single")
    env["BUSCO_STUB_LAYOUT"] = "flat"
    completed = subprocess.run(
        ["bash", str(CORE_PATH)],
        cwd=REPO_ROOT,
        env=env,
        capture_output=True,
        text=True,
        timeout=180,
        check=False,
    )

    assert completed.returncode == 0, completed.stdout + "\n" + completed.stderr
    assert "No such file or directory" not in completed.stdout
    assert "No such file or directory" not in completed.stderr
    _assert_expected_outputs(workspace / "output" / "input_generation", expected_last_mode="single")


def test_gg_input_generation_single_mode_uses_relative_busco_output_path(tmp_path: Path):
    input_dir = _write_direct_species_fixture(tmp_path)
    workspace = tmp_path / "single_relative_busco_workspace"
    _write_minimal_ete_taxonomy_db(workspace)
    _write_runtime_busco_dataset(workspace)
    fake_bin = _install_fake_toolchain(tmp_path)

    env = _core_env(workspace=workspace, input_dir=input_dir, fake_bin=fake_bin, mode="single")
    env["BUSCO_STUB_STRIP_ABSOLUTE_OUT"] = "1"
    completed = subprocess.run(
        ["bash", str(CORE_PATH)],
        cwd=REPO_ROOT,
        env=env,
        capture_output=True,
        text=True,
        timeout=180,
        check=False,
    )

    assert completed.returncode == 0, completed.stdout + "\n" + completed.stderr
    _assert_expected_outputs(workspace / "output" / "input_generation", expected_last_mode="single")


def test_gg_input_generation_single_mode_auto_selects_default_manifest(tmp_path: Path):
    input_dir = _write_direct_species_fixture(tmp_path)
    workspace = tmp_path / "manifest_workspace"
    manifest_path = _write_default_download_manifest(workspace, input_dir)
    _write_minimal_ete_taxonomy_db(workspace)
    _write_runtime_busco_dataset(workspace)
    fake_bin = _install_fake_toolchain(tmp_path)

    completed = _run_core(workspace=workspace, input_dir=None, fake_bin=fake_bin, mode="single")

    assert "Auto-selected download_manifest:" in completed.stdout
    output_root = workspace / "output" / "input_generation"
    summary_dir = output_root / "annotation_summary"
    assert (output_root / "species_cds" / "Arabidopsis_thaliana_direct.cds.fa.gz").exists()
    assert (output_root / "species_cds" / "Oryza_sativa_direct.cds.fa.gz").exists()
    assert (output_root / "species_gff" / "Arabidopsis_thaliana_direct.gff.gz").exists()
    assert (output_root / "species_gff" / "Oryza_sativa_direct.gff.gz").exists()
    assert (output_root / "species_genome" / "Arabidopsis_thaliana_direct.genome.fa.gz").exists()
    assert (output_root / "species_genome" / "Oryza_sativa_direct.genome.fa.gz").exists()
    assert (output_root / "species_cds_busco_full" / "Arabidopsis_thaliana.busco.full.tsv").exists()
    assert (output_root / "species_cds_busco_full" / "Oryza_sativa.busco.full.tsv").exists()
    assert (summary_dir / "annotation_summary.tsv").exists()
    assert (summary_dir / "busco_cds.pdf").exists()
    assert (summary_dir / "busco_cds.svg").exists()

    runs = _read_tsv_rows(output_root / "gg_input_generation_runs.tsv")
    assert runs[-1]["input_generation_mode"] == "single"
    assert runs[-1]["stage_species_busco_status"] == "ok"
    assert runs[-1]["stage_multispecies_summary_status"] == "ok"
    assert runs[-1]["download_manifest"] == str(manifest_path)


def test_gg_input_generation_auto_selects_single_versioned_tsv_manifest(tmp_path: Path):
    input_dir = _write_direct_species_fixture(tmp_path)
    workspace = tmp_path / "versioned_manifest_workspace"
    manifest_path = _write_tsv_download_manifest(workspace, input_dir)
    _write_minimal_ete_taxonomy_db(workspace)
    _write_runtime_busco_dataset(workspace)
    fake_bin = _install_fake_toolchain(tmp_path)

    completed = _run_core(workspace=workspace, input_dir=None, fake_bin=fake_bin, mode="single")

    assert f"Auto-selected download_manifest: {manifest_path}" in completed.stdout
    output_root = workspace / "output" / "input_generation"
    runs = _read_tsv_rows(output_root / "gg_input_generation_runs.tsv")
    assert runs[-1]["download_manifest"] == str(manifest_path)


def test_provenance_rebuild_reuses_verified_download_cache(tmp_path: Path):
    """Reformat stale derived outputs without redownloading unchanged inputs."""
    input_dir = _write_direct_species_fixture(tmp_path)
    workspace = tmp_path / "cache_rebuild_workspace"
    _write_tsv_download_manifest(workspace, input_dir)
    _write_minimal_ete_taxonomy_db(workspace)
    fake_bin = _install_fake_toolchain(tmp_path)
    env = _core_env(workspace, None, fake_bin, "single")
    env.update(
        overwrite="0",
        artifact_stale_policy="rebuild",
        download_dir=str(workspace / "downloads" / "input_cache"),
        run_validate_inputs="0",
        run_cds_fx2tab="0",
        run_species_busco="0",
        run_multispecies_summary="0",
    )

    def run():
        result = subprocess.run(
            ["bash", str(CORE_PATH)], cwd=REPO_ROOT, env=env,
            capture_output=True, text=True, timeout=180, check=False,
        )
        assert result.returncode == 0, result.stdout + "\n" + result.stderr
        return result

    first = run()
    assert "files downloaded=6" in first.stdout
    root = workspace / "output" / "input_generation"
    cache = Path(env["download_dir"])
    cached = {
        path: (path.read_bytes(), path.stat().st_mtime_ns)
        for path in cache.rglob("*")
        if path.is_file() and not path.name.endswith((".lock", ".lock.guard"))
    }
    assert len(cached) == 6
    formatted = {
        path.relative_to(root): gzip.decompress(path.read_bytes())
        for dirname in ("species_cds", "species_gff", "species_genome")
        for path in (root / dirname).glob("*.gz")
    }
    manifest = root / "artifact_provenance" / "format.single.json"
    payload = json.loads(manifest.read_text())
    payload["parameters"]["format_contract_version"] = "8"
    manifest.write_text(json.dumps(payload))

    rebuilt = run()
    assert "Staging formatted-input outputs" in rebuilt.stdout
    assert "files downloaded=0" in rebuilt.stdout
    assert cached == {
        path: (path.read_bytes(), path.stat().st_mtime_ns) for path in cached
    }
    assert json.loads(manifest.read_text())["parameters"]["format_contract_version"] == "34"
    assert len(list((root / "species_cds").glob("*.fa.gz"))) == 2
    assert formatted == {
        path: gzip.decompress((root / path).read_bytes()) for path in formatted
    }

    env["overwrite"] = "1"
    explicit_refresh = run()
    assert "files downloaded=6" in explicit_refresh.stdout
    assert any(path.stat().st_mtime_ns != value[1] for path, value in cached.items())


def test_failed_format_rebuild_preserves_all_outputs_and_success_relocates_metadata(tmp_path):
    input_dir = _write_direct_species_fixture(tmp_path)
    workspace = tmp_path / "atomic_workspace"
    _write_minimal_ete_taxonomy_db(workspace)
    fake_bin = _install_fake_toolchain(tmp_path)
    env = _core_env(workspace, input_dir, fake_bin, "single")
    env.update(overwrite="0", artifact_stale_policy="rebuild", run_validate_inputs="0",
               run_cds_fx2tab="0", run_species_busco="0", run_multispecies_summary="0")
    # Exercise configured output overrides as well as the normal summary path.
    root = workspace / "output/input_generation"
    for kind in ("species_cds", "species_gff", "species_genome"):
        env[kind + "_dir"] = str(workspace / "custom" / kind)

    def run():
        return subprocess.run(["bash", str(CORE_PATH)], cwd=REPO_ROOT, env=env,
                              capture_output=True, text=True, timeout=180)

    first = run()
    assert first.returncode == 0, first.stdout + first.stderr
    manifest = root / "artifact_provenance/format.single.json"
    summary = root / "gg_input_generation_species.tsv"
    output_paths = [path for kind in ("species_cds", "species_gff", "species_genome")
                    for path in Path(env[kind + "_dir"]).rglob("*") if path.is_file()]
    assert output_paths
    assert summary.is_file()
    before = {path: (path.read_bytes(), path.stat().st_mtime_ns)
              for path in [*output_paths, summary, manifest]}
    absent = input_dir.with_name("temporarily_absent")
    input_dir.rename(absent)
    failed = run()
    assert failed.returncode != 0, failed.stdout + failed.stderr
    assert before == {path: (path.read_bytes(), path.stat().st_mtime_ns) for path in before}
    absent.rename(input_dir)
    # One species succeeds before the other fails: partial outputs stay private.
    bad_cds = input_dir / "Oryza_sativa/Oryza_sativa.cds.fa"
    bad_cds.write_bytes(b">gene1\nATGAAA\xff\n")
    failed = run()
    assert failed.returncode != 0, failed.stdout + failed.stderr
    assert before == {path: (path.read_bytes(), path.stat().st_mtime_ns) for path in before}
    import shutil

    shutil.rmtree(bad_cds.parent)
    succeeded = run()
    assert succeeded.returncode == 0, succeeded.stdout + succeeded.stderr
    for kind in ("species_cds", "species_gff", "species_genome"):
        directory = Path(env[kind + "_dir"])
        assert not list(directory.glob("Oryza_sativa*"))
        assert list(directory.glob("Arabidopsis_thaliana*"))
        for audit in directory.glob("*.json"):
            assert "formatted-inputs." not in audit.read_text()
    with summary.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert len(rows) == 1
    for key in ("cds_output_path", "gff_output_path", "genome_output_path",
                "gff_repair_audit_path", "cds_gff_grouping_audit_path"):
        assert Path(rows[0][key]).is_file()
        assert "formatted-inputs." not in rows[0][key]
    assert manifest.read_bytes() != before[manifest][0]
    assert not list(workspace.rglob("formatted-inputs.*"))


def test_gg_input_generation_rejects_ambiguous_auto_discovered_manifests(tmp_path: Path):
    input_dir = _write_direct_species_fixture(tmp_path)
    workspace = tmp_path / "ambiguous_manifest_workspace"
    xlsx_manifest = _write_default_download_manifest(workspace, input_dir)
    tsv_manifest = _write_tsv_download_manifest(workspace, input_dir)
    fake_bin = _install_fake_toolchain(tmp_path)
    env = _core_env(workspace=workspace, input_dir=None, fake_bin=fake_bin, mode="single")

    completed = subprocess.run(
        ["bash", str(CORE_PATH)],
        cwd=REPO_ROOT,
        env=env,
        capture_output=True,
        text=True,
        timeout=180,
        check=False,
    )

    assert completed.returncode == 1
    assert "Multiple input-generation download manifests were discovered" in completed.stdout
    assert str(xlsx_manifest) in completed.stdout
    assert str(tsv_manifest) in completed.stdout
    assert "Set download_manifest explicitly" in completed.stdout


def test_gg_input_generation_array_mode_end_to_end_with_parallel_workers(tmp_path: Path):
    input_dir = _write_direct_species_fixture(tmp_path)
    workspace = tmp_path / "array_workspace"
    _write_minimal_ete_taxonomy_db(workspace)
    fake_bin = _install_fake_toolchain(tmp_path)

    _write_runtime_busco_dataset(workspace)
    _run_core(workspace=workspace, input_dir=input_dir, fake_bin=fake_bin, mode="array_prepare",
              require_genome=True, require_cds=True, require_gff=True)

    worker1 = _run_core_async(
        workspace=workspace, input_dir=input_dir, fake_bin=fake_bin, mode="array_worker", task_id=1,
        require_genome=True, require_cds=True, require_gff=True,
    )
    worker2 = _run_core_async(
        workspace=workspace, input_dir=input_dir, fake_bin=fake_bin, mode="array_worker", task_id=2,
        require_genome=True, require_cds=True, require_gff=True,
    )
    stdout1, stderr1 = worker1.communicate(timeout=180)
    stdout2, stderr2 = worker2.communicate(timeout=180)
    assert worker1.returncode == 0, stdout1 + "\n" + stderr1
    assert worker2.returncode == 0, stdout2 + "\n" + stderr2

    provenance_dir = workspace / "output" / "input_generation" / "artifact_provenance"
    busco_manifests = sorted(provenance_dir.glob("busco.*.json"))
    assert len(busco_manifests) == 2
    for manifest_path in busco_manifests:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        assert manifest["parameters"]["busco_lineage_resolved"] == "eukaryota_odb12"

    _run_core(workspace=workspace, input_dir=input_dir, fake_bin=fake_bin, mode="array_finalize",
              require_genome=True, require_cds=True, require_gff=True)
    assert len(_read_tsv_rows(workspace / "output" / "input_generation" / "species_mapping_qc.tsv")) == 2

    _assert_expected_outputs(workspace / "output" / "input_generation", expected_last_mode="array_finalize")
    single_workspace = tmp_path / "single_comparison_workspace"
    _write_minimal_ete_taxonomy_db(single_workspace)
    _write_runtime_busco_dataset(single_workspace)
    _run_core(workspace=single_workspace, input_dir=input_dir, fake_bin=fake_bin, mode="single")
    for directory in ("species_cds", "species_gff", "species_genome", "species_cds_fx2tab"):
        array_dir = workspace / "output" / "input_generation" / directory
        single_dir = single_workspace / "output" / "input_generation" / directory
        # Biological outputs are equivalent; audit JSON embeds workspace paths.
        array_files = sorted(path.name for path in array_dir.iterdir() if path.name.endswith((".gz", ".tsv")))
        assert array_files == sorted(path.name for path in single_dir.iterdir() if path.name.endswith((".gz", ".tsv")))
        for name in array_files:
            if name.endswith(".gz"):
                with gzip.open(array_dir / name, "rb") as first, gzip.open(single_dir / name, "rb") as second:
                    assert first.read() == second.read()
            else:
                assert (array_dir / name).read_bytes() == (single_dir / name).read_bytes()


def test_required_genome_worker_does_not_receipt_header_only_fasta(tmp_path: Path):
    input_dir = _write_direct_species_fixture(tmp_path)
    (input_dir / "Arabidopsis_thaliana" / "Arabidopsis_thaliana.genome.fa").write_text(">chr1\n")
    workspace = tmp_path / "required_genome_workspace"
    _write_minimal_ete_taxonomy_db(workspace)
    fake_bin = _install_fake_toolchain(tmp_path)
    _run_core(workspace, input_dir, fake_bin, "array_prepare", require_genome=True)
    failed = subprocess.run(
        ["bash", str(CORE_PATH)], cwd=REPO_ROOT,
        env=_core_env(workspace, input_dir, fake_bin, "array_worker", 1, require_genome=True),
        capture_output=True, text=True, timeout=180, check=False,
    )
    assert failed.returncode != 0
    assert "Required formatted genome is missing or invalid" in failed.stderr
    receipt = workspace / "output" / "input_generation" / "tmp" / "task_plan.json.completed" / "1.json"
    assert not receipt.exists()


def test_required_genome_worker_rejects_reused_truncated_output(tmp_path: Path):
    input_dir = _write_direct_species_fixture(tmp_path)
    workspace = tmp_path / "truncated_genome_workspace"
    _write_minimal_ete_taxonomy_db(workspace)
    fake_bin = _install_fake_toolchain(tmp_path)
    prepare_env = _core_env(workspace, input_dir, fake_bin, "array_prepare", require_genome=True)
    prepare_env["overwrite"] = "0"
    prepared = subprocess.run(
        ["bash", str(CORE_PATH)], cwd=REPO_ROOT, env=prepare_env,
        capture_output=True, text=True, timeout=180, check=False,
    )
    assert prepared.returncode == 0, prepared.stdout + "\n" + prepared.stderr
    genome_dir = workspace / "output" / "input_generation" / "species_genome"
    genome_dir.mkdir(parents=True, exist_ok=True)
    genome = genome_dir / "Arabidopsis_thaliana_genome.fa.gz"
    genome.write_bytes(gzip.compress(b">chr1\nATGAAATTT\n")[:-4])
    env = _core_env(workspace, input_dir, fake_bin, "array_worker", 1, require_genome=True)
    env["overwrite"] = "0"
    failed = subprocess.run(
        ["bash", str(CORE_PATH)], cwd=REPO_ROOT, env=env,
        capture_output=True, text=True, timeout=180, check=False,
    )
    assert failed.returncode != 0
    assert "Required formatted genome is missing or invalid" in failed.stderr
    receipt = workspace / "output" / "input_generation" / "tmp" / "task_plan.json.completed" / "1.json"
    assert not receipt.exists()


def test_required_cds_accepts_gff_and_genome_derived_output(tmp_path: Path):
    input_dir = _write_direct_species_fixture(tmp_path)
    (input_dir / "Arabidopsis_thaliana" / "Arabidopsis_thaliana.cds.fa").unlink()
    workspace = tmp_path / "derived_cds_workspace"
    _write_minimal_ete_taxonomy_db(workspace)
    _write_runtime_busco_dataset(workspace)
    fake_bin = _install_fake_toolchain(tmp_path)
    _run_core(workspace, input_dir, fake_bin, "array_prepare", require_cds=True)
    _run_core(workspace, input_dir, fake_bin, "array_worker", task_id=1, require_cds=True)
    root = workspace / "output" / "input_generation"
    assert (root / "tmp" / "task_plan.json.completed" / "1.json").is_file()
    assert list((root / "species_cds").glob("Arabidopsis_thaliana*.fa.gz"))


def test_array_keeps_cds_only_species_when_gff_requirement_is_off(tmp_path: Path):
    input_dir = _write_direct_species_fixture(tmp_path)
    (input_dir / "Arabidopsis_thaliana" / "Arabidopsis_thaliana.gff").unlink()
    workspace = tmp_path / "cds_only_array_workspace"
    _write_minimal_ete_taxonomy_db(workspace)
    fake_bin = _install_fake_toolchain(tmp_path)

    for mode, task_id in (("array_prepare", None), ("array_worker", 1),
                          ("array_worker", 2), ("array_finalize", None)):
        env = _core_env(workspace, input_dir, fake_bin, mode, task_id)
        env.update(run_validate_inputs="0", run_cds_fx2tab="0",
                   run_species_busco="0", run_multispecies_summary="0")
        completed = subprocess.run(["bash", str(CORE_PATH)], cwd=REPO_ROOT,
                                   env=env, capture_output=True, text=True,
                                   timeout=180, check=False)
        assert completed.returncode == 0, completed.stdout + "\n" + completed.stderr

    root = workspace / "output" / "input_generation"
    rows = _read_tsv_rows(root / "gg_input_generation_species.tsv")
    assert len(rows) == 2
    cds_only = next(row for row in rows if row["species_prefix"] == "Arabidopsis_thaliana")
    assert cds_only["cds_output_path"]
    assert cds_only["gff_output_path"] == ""
    assert (root / "tmp" / "task_plan.json.completed" / "1.json").is_file()
    stats = json.loads((root / "tmp" / "merged_task_stats.json").read_text())
    assert stats["num_species_gff_files"] == 1
    assert len(list((root / "species_gff").glob("*.gz"))) == 1
    assert _read_tsv_rows(root / "gg_input_generation_runs.tsv")[-1]["num_species_gff"] == "1"

    single_workspace = tmp_path / "cds_only_single_workspace"
    _write_minimal_ete_taxonomy_db(single_workspace)
    single_env = _core_env(single_workspace, input_dir, fake_bin, "single")
    single_env.update(run_validate_inputs="0", run_cds_fx2tab="0",
                      run_species_busco="0", run_multispecies_summary="0")
    single = subprocess.run(
        ["bash", str(CORE_PATH)], cwd=REPO_ROOT, env=single_env,
        capture_output=True, text=True, timeout=180, check=False,
    )
    assert single.returncode == 0, single.stdout + "\n" + single.stderr
    single_root = single_workspace / "output" / "input_generation"
    assert _read_tsv_rows(single_root / "gg_input_generation_runs.tsv")[-1]["num_species_gff"] == "1"




def test_array_cds_only_validates_and_completes_busco_with_native_receipts(tmp_path: Path):
    input_dir = _write_direct_species_fixture(tmp_path)
    for gff in input_dir.glob("*/*.gff"):
        gff.unlink()
    workspace = tmp_path / "validated_cds_only_workspace"
    _write_minimal_ete_taxonomy_db(workspace)
    _write_runtime_busco_dataset(workspace)
    fake_bin = _install_fake_toolchain(tmp_path)

    for mode, task_id in (("array_prepare", None), ("array_worker", 1),
                          ("array_worker", 2), ("array_finalize", None)):
        _run_core(workspace, input_dir, fake_bin, mode, task_id, require_cds=True)

    root = workspace / "output" / "input_generation"
    rows = _read_tsv_rows(root / "gg_input_generation_species.tsv")
    assert len(rows) == 2
    assert all(row["gff_output_path"] == "" for row in rows)
    for index in (1, 2):
        receipt = json.loads((root / "tmp" / "task_plan.json.completed" / f"{index}.json").read_text())
        assert any(path.endswith(".busco.full.tsv") for path in receipt["files"])
        assert not any(path.endswith(".mapping.json") for path in receipt["files"])
    run = _read_tsv_rows(root / "gg_input_generation_runs.tsv")[-1]
    assert run["stage_validate_status"] == "ok"
    assert run["num_species_busco_full"] == "2"
    assert run["num_species_busco_short"] == "2"
    assert all(row["qc_status"] == "not_recorded" for row in _read_tsv_rows(root / "species_mapping_qc.tsv"))


def test_array_cds_gff_without_optional_genomes_finalizes_with_native_receipts(tmp_path: Path):
    input_dir = _write_direct_species_fixture(tmp_path)
    for genome in input_dir.glob("*/*.genome.fa"):
        genome.unlink()
    workspace = tmp_path / "cds_gff_without_genomes"
    _write_minimal_ete_taxonomy_db(workspace)
    _write_runtime_busco_dataset(workspace)
    fake_bin = _install_fake_toolchain(tmp_path)

    def run(mode, task_id=None):
        env = _core_env(workspace, input_dir, fake_bin, mode, task_id, require_cds=True)
        env.update(strict="1", overwrite="0", run_species_taxonomy="1")
        result = subprocess.run(["bash", str(CORE_PATH)], cwd=REPO_ROOT, env=env,
                                capture_output=True, text=True, timeout=180)
        assert result.returncode == 0, result.stdout + result.stderr

    for mode, index in (("array_prepare", None), ("array_worker", 1), ("array_worker", 2)):
        run(mode, index)
    root = workspace / "output/input_generation"
    # Imported CDS/GFF-only workers need not create an unused genome directory.
    optional = root / "species_genome"
    if optional.exists():
        optional.rmdir()
    receipts = [json.loads((root / f"tmp/task_plan.json.completed/{i}.json").read_text())
                for i in (1, 2)]
    assert all(not any("/species_genome/" in path for path in receipt["files"]) for receipt in receipts)
    for _ in range(2):
        run("array_finalize")
        for receipt in receipts:
            assert all(hashlib.sha256(Path(path).read_bytes()).hexdigest() == sha
                       for path, sha in receipt["files"].items())
    assert all(row["genome_output_path"] == "" for row in
               _read_tsv_rows(root / "gg_input_generation_species.tsv"))
    qc = _read_tsv_rows(root / "species_mapping_qc.tsv")
    assert len(qc) == 2 and all(row["qc_status"] == "available" for row in qc)
    assert (workspace / "output/species_taxonomy/species_taxonomy.tsv").is_file()


@pytest.mark.parametrize("mode", ["single", "array"])
def test_strict_mixed_optional_gff_inputs_validate_every_species(tmp_path: Path, mode):
    input_dir = _write_direct_species_fixture(tmp_path)
    (input_dir / "Arabidopsis_thaliana/Arabidopsis_thaliana.gff").unlink()
    for genome in input_dir.glob("*/*.genome.fa"):
        genome.unlink()
    workspace = tmp_path / "strict_mixed_roles"
    _write_minimal_ete_taxonomy_db(workspace)
    _write_runtime_busco_dataset(workspace)
    fake_bin = _install_fake_toolchain(tmp_path)

    def run(phase, index=None, succeeds=True):
        env = _core_env(workspace, input_dir, fake_bin, phase, index, require_cds=True)
        env.update(strict="1", overwrite="0", run_species_taxonomy="1")
        result = subprocess.run(["bash", str(CORE_PATH)], cwd=REPO_ROOT, env=env,
                                capture_output=True, text=True, timeout=180)
        assert (result.returncode == 0) == succeeds, result.stdout + result.stderr
        return result

    root = workspace / "output/input_generation"
    if mode == "array":
        for phase, index in (("array_prepare", None), ("array_worker", 1), ("array_worker", 2)):
            run(phase, index)
        receipts = [json.loads((root / f"tmp/task_plan.json.completed/{i}.json").read_text()) for i in (1, 2)]
        before = {path: (hashlib.sha256(Path(path).read_bytes()).hexdigest(), Path(path).stat().st_mtime_ns)
                  for receipt in receipts for path in receipt["files"]}
        for _ in range(2):
            result = run("array_finalize")
            assert before == {path: (hashlib.sha256(Path(path).read_bytes()).hexdigest(), Path(path).stat().st_mtime_ns)
                              for path in before}
    else:
        result = run("single")
    rows = _read_tsv_rows(root / "gg_input_generation_species.tsv")
    assert len(rows) == 2
    assert sum(bool(row["gff_output_path"]) for row in rows) == 1
    assert not any(row["genome_output_path"] for row in rows)
    assert (workspace / "output/species_taxonomy/species_taxonomy.tsv").is_file()
    assert "Longest CDS validation summary: species_checked=2, species_passed=2" in result.stdout
    assert "CDS-to-GFF mapping validation summary: species_checked=1, species_passed=1" in result.stdout
    assert _read_tsv_rows(root / "gg_input_generation_runs.tsv")[-1]["stage_validate_status"] == "ok"
    if mode == "array":
        source = next((root / "species_gff").glob("*.gff.gz"))
        (source.parent / "Orphan_extra.gff.gz").write_bytes(source.read_bytes())
        failed = run("array_finalize", succeeds=False)
        assert "Undeclared formatted GFF outputs" in failed.stderr


def test_array_transcript_orf_audits_are_required_completion_outputs(tmp_path: Path):
    input_dir = _write_direct_species_fixture(tmp_path)
    for species in ("Arabidopsis_thaliana", "Oryza_sativa"):
        _write_text(input_dir / species / f"{species}.cds.fa",
                    ">forward\nCCCATGAAATAACCCC\n>reverse\nGGGGTTATTTCATGGG\n")
    workspace = tmp_path / "transcript_orfs"
    workspace.mkdir()
    manifest = workspace / "transcripts.tsv"
    with manifest.open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=["provider", "id", "species_key", "cds_url", "cds_input_type"], delimiter="\t")
        writer.writeheader()
        for species in ("Arabidopsis_thaliana", "Oryza_sativa"):
            writer.writerow(dict(provider="local", id=species, species_key=species,
                                 cds_url=(input_dir / species / f"{species}.cds.fa").as_uri(),
                                 cds_input_type="transcriptome"))
    _write_minimal_ete_taxonomy_db(workspace)
    _write_runtime_busco_dataset(workspace)
    fake_bin = _install_fake_toolchain(tmp_path)
    for mode, task_id in (("array_prepare", None), ("array_worker", 1),
                          ("array_worker", 2), ("array_finalize", None)):
        env = _core_env(workspace, None, fake_bin, mode, task_id, require_cds=True)
        env.update(provider="all", download_manifest=str(manifest), download_dir=str(workspace / "downloads"),
                   strict="1", overwrite="0", run_species_taxonomy="1")
        result = subprocess.run(["bash", str(CORE_PATH)], cwd=REPO_ROOT, env=env,
                                capture_output=True, text=True, timeout=180)
        assert result.returncode == 0, result.stdout + result.stderr
    plan = workspace / "output/input_generation/tmp/task_plan.json"
    rows = _read_tsv_rows(workspace / "output/input_generation/gg_input_generation_species.tsv")
    assert all(row["cds_input_type"] == "transcriptome" for row in rows)
    for row in rows:
        with gzip.open(row["cds_output_path"], "rt") as stream:
            assert [line.strip() for line in stream if not line.startswith(">")] == ["ATGAAATAA", "ATGAAATAA"]
    for index in (1, 2):
        receipt = json.loads(Path(str(plan) + f".completed/{index}.json").read_text())
        audits = [path for path in receipt["files"] if path.endswith(".orf-extraction.json")]
        assert len(audits) == 1
        assert json.loads(Path(audits[0]).read_text())["coordinate_system"] == "source transcript; not genomic"
        command = [sys.executable, str(REPO_ROOT / "workflow/support/input_generation_array_state.py"),
                   "verify", "--task-plan", str(plan), "--task-index", str(index)]
        assert subprocess.run(command, capture_output=True).returncode == 0
        Path(audits[0]).write_text("{}\n")
        assert subprocess.run(command, capture_output=True).returncode != 0


def test_gg_input_generation_missing_input_dirs_do_not_emit_find_errors(tmp_path: Path):
    workspace = tmp_path / "missing_inputs_workspace"
    workspace.mkdir(parents=True, exist_ok=True)
    fake_bin = _install_fake_toolchain(tmp_path)

    completed = subprocess.run(
        ["bash", str(CORE_PATH)],
        cwd=REPO_ROOT,
        env=_core_env(workspace=workspace, input_dir=None, fake_bin=fake_bin, mode="single"),
        capture_output=True,
        text=True,
        timeout=180,
        check=False,
    )

    assert completed.returncode != 0
    assert "No such file or directory" not in completed.stderr
    assert "No input source was specified for formatting." in completed.stdout
    assert "Set one of input_dir / download_manifest." in completed.stdout


def test_array_manifest_workers_and_incomplete_finalize_preserve_summary(tmp_path):
    input_dir = _write_direct_species_fixture(tmp_path)
    workspace = tmp_path / "manifest_array_workspace"
    _write_minimal_ete_taxonomy_db(workspace)
    _write_runtime_busco_dataset(workspace)
    _write_tsv_download_manifest(workspace, input_dir)
    fake_bin = _install_fake_toolchain(tmp_path)
    _run_core(workspace=workspace, input_dir=None, fake_bin=fake_bin, mode="array_prepare")
    root = workspace / "output" / "input_generation"
    task_root = root / "tmp" / "task_plan.json.tasks"
    assert (task_root / "1.json").is_file()
    assert (task_root / "2.json").is_file()
    staged = json.loads((task_root / "1.json").read_text())["task"]
    assert Path(staged["cds_path"]).is_file()
    _run_core(workspace=workspace, input_dir=None, fake_bin=fake_bin, mode="array_worker", task_id=1)
    summary = root / "gg_input_generation_species.tsv"
    summary.write_text("previous canonical summary\n")
    result = subprocess.run(["bash", str(CORE_PATH)], cwd=REPO_ROOT,
                            env=_core_env(workspace, None, fake_bin, "array_finalize"),
                            capture_output=True, text=True, timeout=180)
    assert result.returncode != 0
    assert summary.read_text() == "previous canonical summary\n"
    _run_core(workspace=workspace, input_dir=None, fake_bin=fake_bin, mode="array_worker", task_id=2)
    _run_core(workspace=workspace, input_dir=None, fake_bin=fake_bin, mode="array_finalize")
    assert len(_read_tsv_rows(summary)) == 2
    assert (root / "tmp" / "task_plan.json").is_file()


def test_array_failed_busco_worker_retries_without_completed_receipt(tmp_path):
    input_dir = _write_direct_species_fixture(tmp_path)
    workspace = tmp_path / "retry_array_workspace"
    _write_minimal_ete_taxonomy_db(workspace)
    _write_runtime_busco_dataset(workspace)
    fake_bin = _install_fake_toolchain(tmp_path)
    busco = fake_bin / "busco"
    busco.write_text(busco.read_text().replace("import os\n", 'import os\nif os.environ.get("GG_TEST_FAIL_BUSCO"):\n    raise SystemExit(43)\n'))
    _run_core(workspace=workspace, input_dir=input_dir, fake_bin=fake_bin, mode="array_prepare")
    env = _core_env(workspace, input_dir, fake_bin, "array_worker", 1)
    env["overwrite"] = "0"
    env["GG_TEST_FAIL_BUSCO"] = "1"
    failed = subprocess.run(["bash", str(CORE_PATH)], cwd=REPO_ROOT, env=env,
                            capture_output=True, text=True, timeout=180)
    assert failed.returncode != 0
    root = workspace / "output" / "input_generation" / "tmp"
    assert (root / "task_stats_shards" / "1.json").is_file()
    assert not (root / "task_plan.json.completed" / "1.json").exists()
    checkpoint_root = workspace / "output/input_generation/tmp/stage_checkpoints"
    assert (checkpoint_root / "format.Arabidopsis_thaliana.json").is_file()
    assert (checkpoint_root / "validate.Arabidopsis_thaliana.json").is_file()
    _forbid_format_and_validation(fake_bin)
    del env["GG_TEST_FAIL_BUSCO"]
    resumed = subprocess.run(["bash", str(CORE_PATH)], cwd=REPO_ROOT, env=env,
                             capture_output=True, text=True, timeout=180)
    assert resumed.returncode == 0, resumed.stdout + resumed.stderr
    assert "Reused verified input formatting: Arabidopsis_thaliana" in resumed.stdout
    assert "Reused verified CDS/GFF validation: task 1" in resumed.stdout
    pending = subprocess.run([sys.executable, str(REPO_ROOT / "workflow" / "support" / "input_generation_array_state.py"),
                              "pending", "--task-plan", str(root / "task_plan.json")],
                             capture_output=True, text=True, timeout=30)
    assert pending.returncode == 0, pending.stderr
    assert pending.stdout.strip() == "2"


def _forbid_format_and_validation(fake_bin):
    _write_text(fake_bin / "python", textwrap.dedent(f"""\
        #!/bin/sh
        case "$1" in
          */run_input_generation_task.py)
            describe=0
            for arg in "$@"; do [ "$arg" != --describe-only ] || describe=1; done
            [ "$describe" = 1 ] || exit 91
            ;;
          */validate_cds_gff_mapping.py|*/validate_longest_cds_selection.py) exit 92 ;;
        esac
        exec '{sys.executable}' "$@"
        """), mode=0o755)
    seqkit = fake_bin / "seqkit"
    allowed = fake_bin / "seqkit_allowed"
    seqkit.rename(allowed)
    _write_text(seqkit, f'#!/bin/sh\n[ "$1" != fx2tab ] || exit 93\nexec "{allowed}" "$@"\n', mode=0o755)


@pytest.mark.parametrize('changed', [None, 'cds', 'short', 'required_archive'])
def test_array_resume_preserves_legacy_busco_contract_and_rejects_changed_outputs(tmp_path, changed):
    input_dir = _write_direct_species_fixture(tmp_path)
    workspace = tmp_path / 'legacy_busco_workspace'
    fake_bin = _install_fake_toolchain(tmp_path)
    _write_minimal_ete_taxonomy_db(workspace)
    _write_runtime_busco_dataset(workspace)
    _run_core(workspace, input_dir, fake_bin, 'array_prepare')
    _run_core(workspace, input_dir, fake_bin, 'array_worker', 1)
    root = workspace / 'output/input_generation'
    manifest = root / 'artifact_provenance/busco.Arabidopsis_thaliana.json'
    value = json.loads(manifest.read_text())
    archive = root / 'species_cds_busco_full/single_copy/Arabidopsis_thaliana.json.gz'
    archive.unlink()
    if changed != 'required_archive':
        value['outputs'] = [entry for entry in value['outputs'] if entry['label'] != 'busco_single_copy']
        manifest.write_text(json.dumps(value))
    _forbid_format_and_validation(fake_bin)
    (fake_bin / 'busco').write_text('#!/bin/sh\nexit 94\n')
    if changed == 'cds':
        # The directory also contains mapping/proof sidecars; directory order
        # must not decide which artifact this corruption test modifies.
        cds, = (root / 'species_cds').glob('Arabidopsis*.fa.gz')
        cds.write_bytes(cds.read_bytes() + b'changed')
    elif changed == 'short':
        short = root / 'species_cds_busco_short/Arabidopsis_thaliana.busco.short.txt'
        short.write_text(short.read_text() + 'changed\n')
    env = _core_env(workspace, input_dir, fake_bin, 'array_worker', 1)
    env['overwrite'] = '0'
    result = subprocess.run(['bash', str(CORE_PATH)], cwd=REPO_ROOT, env=env,
                            capture_output=True, text=True, timeout=180)
    if changed is None:
        assert result.returncode == 0, result.stdout + result.stderr
        assert 'Skipped BUSCO:' in result.stdout
        receipt = json.loads((root / 'tmp/task_plan.json.completed/1.json').read_text())
        assert not any('/single_copy/' in path for path in receipt['files'])
        assert any(path.endswith('.busco.full.tsv') for path in receipt['files'])
    else:
        assert result.returncode != 0
    assert not archive.exists()


@pytest.mark.parametrize("proof", ["current", "obsolete", "missing_details", "changed_implementation",
                                  "different_options", "missing_genome", "changed_summary",
                                  "changed_raw_genome", "changed_formatted_genome"])
def test_array_finalize_reuses_only_complete_current_qc(tmp_path, proof):
    input_dir = _write_direct_species_fixture(tmp_path)
    workspace = tmp_path / "workspace"
    fake_bin = _install_fake_toolchain(tmp_path)
    _write_minimal_ete_taxonomy_db(workspace)
    _write_runtime_busco_dataset(workspace)
    _run_core(workspace, input_dir, fake_bin, "array_prepare")
    for index in (1, 2):
        _run_core(workspace, input_dir, fake_bin, "array_worker", index)
    root = workspace / "output/input_generation"
    checkpoint = root / "tmp/stage_checkpoints/validate.Arabidopsis_thaliana.json"
    if proof == "obsolete":
        payload = json.loads(checkpoint.read_text())
        payload["parameters"]["validation_contract_version"] = "obsolete"
        checkpoint.write_text(json.dumps(payload))
    elif proof in ("missing_details", "changed_implementation", "different_options"):
        # Legacy aggregate QC remains valid data, but cannot restore diagnostics.
        for stage in ("mapping", "longest"):
            qc = root / f"tmp/task_stats_shards/1.{stage}.json"
            payload = json.loads(qc.read_text())
            if proof == "missing_details":
                payload.pop("species_results")
            elif proof == "changed_implementation":
                payload["validation_implementation"] = "0" * 64
            else:
                payload["validation_options"]["missing_limit"] = 1
            qc.write_text(json.dumps(payload))
        sys.path.insert(0, str(REPO_ROOT / "workflow/support"))
        from input_generation_array_state import digest
        receipt = root / "tmp/task_plan.json.completed/1.json"
        payload = json.loads(receipt.read_text())
        for path in list(payload["files"]):
            payload["files"][path] = digest(path)
        receipt.write_text(json.dumps(payload))
        payload = json.loads(checkpoint.read_text())
        for entry in payload["files"].values():
            entry["sha256"] = digest(entry["path"])
        checkpoint.write_text(json.dumps(payload))
    elif proof == "missing_genome":
        formatted = root / "tmp/stage_checkpoints/format.Arabidopsis_thaliana.json"
        payload = json.loads(formatted.read_text())
        del payload["files"]["genome"]
        formatted.write_text(json.dumps(payload))
    elif proof == "changed_summary":
        formatted = root / "tmp/stage_checkpoints/format.Arabidopsis_thaliana.json"
        payload = json.loads(formatted.read_text())
        payload["files"]["summary"]["sha256"] = "0" * 64
        formatted.write_text(json.dumps(payload))
    elif proof == "changed_raw_genome":
        path = input_dir / "Arabidopsis_thaliana/Arabidopsis_thaliana.genome.fa"
        path.write_text(path.read_text() + "A\n")
    elif proof == "changed_formatted_genome":
        path = next((root / "species_genome").glob("Arabidopsis_thaliana*"))
        path.write_bytes(path.read_bytes() + b"changed")
    result = subprocess.run(["bash", str(CORE_PATH)], cwd=REPO_ROOT,
                            env=_core_env(workspace, input_dir, fake_bin, "array_finalize"),
                            capture_output=True, text=True, timeout=180)
    if proof == "current":
        assert result.returncode == 0, result.stdout + result.stderr
        for species in ("Arabidopsis_thaliana", "Oryza_sativa"):
            assert f"Reused verified mapping QC: {species}" in result.stdout
            assert f"Reused verified ownership QC: {species}" in result.stdout
        assert json.loads((root / "tmp/gg_input_generation_longest_cds_stats.json").read_text())["species_passed"] == 2
    elif proof.startswith("changed_") and proof.endswith("genome"):
        assert result.returncode != 0
        assert "Missing, stale, or changed worker completion receipts" in result.stdout + result.stderr
    else:
        assert result.returncode == 0, result.stdout + result.stderr
        assert "Reused verified mapping QC: Arabidopsis_thaliana" not in result.stdout
        assert "Reused verified ownership QC: Arabidopsis_thaliana" not in result.stdout
        assert "Reused verified mapping QC: Oryza_sativa" in result.stdout
        assert "Reused verified ownership QC: Oryza_sativa" in result.stdout
        assert "[Arabidopsis_thaliana] Longest CDS validation OK" in result.stdout


@pytest.mark.parametrize("container_namespace,validation_proof", [
    (False, "current"), (True, "current"), (False, "obsolete"), (True, "absent"),
])
def test_array_lineage_change_imports_only_current_validation(tmp_path, container_namespace, validation_proof):
    # Cover both path namespaces on reuse and both rejection reasons without
    # repeating each identical rejection through a second namespace.
    input_dir = _write_direct_species_fixture(tmp_path)
    source_workspace = tmp_path / "legacy_workspace"
    fake_bin = _install_fake_toolchain(tmp_path)
    _write_minimal_ete_taxonomy_db(source_workspace)
    _write_runtime_busco_dataset(source_workspace)
    _run_core(source_workspace, input_dir, fake_bin, "array_prepare")
    _run_core(source_workspace, input_dir, fake_bin, "array_worker", 1)
    source_root = source_workspace / "output/input_generation"
    # Completion alone cannot certify the current validation contract.
    checkpoints = source_root / "tmp/stage_checkpoints"
    if validation_proof == "absent":
        for path in checkpoints.glob("*.json"):
            path.unlink()
    elif validation_proof == "obsolete":
        path = checkpoints / "validate.Arabidopsis_thaliana.json"
        checkpoint = json.loads(path.read_text())
        checkpoint["parameters"]["validation_contract_version"] = "3"
        path.write_text(json.dumps(checkpoint))
    source_plan = source_root / "tmp/task_plan.json"
    if container_namespace:
        def alias(path):
            return "/workspace/" + str(Path(path).relative_to(source_workspace))
        owner_path = source_root / ".array-plan.json"
        owner = json.loads(owner_path.read_text())
        for key in ("task_plan", "workspace"):
            owner[key] = alias(owner[key])
        owner_path.write_text(json.dumps(owner))
        for path in (Path(str(source_plan) + ".prepared.json"), Path(str(source_plan) + ".completed/1.json")):
            payload = json.loads(path.read_text())
            payload["files"] = {alias(name) if source_workspace in Path(name).parents else name: sha
                                for name, sha in payload["files"].items()}
            path.write_text(json.dumps(payload))
    source_bytes = source_plan.read_bytes()
    import hashlib
    workspace = tmp_path / "embryophyta_workspace"
    _write_minimal_ete_taxonomy_db(workspace)
    _write_runtime_busco_dataset(workspace, "embryophyta_odb12")
    common = dict(overwrite="0", busco_lineage="embryophyta_odb12",
                  resume_from_task_plan=str(source_plan),
                  resume_from_task_plan_sha256=hashlib.sha256(source_bytes).hexdigest(),
                  resume_from_input_generation_root=str(source_root))
    prepare_env = _core_env(workspace, input_dir, fake_bin, "array_prepare")
    prepare_env.update(common)
    result = subprocess.run(["bash", str(CORE_PATH)], cwd=REPO_ROOT, env=prepare_env,
                            capture_output=True, text=True, timeout=180)
    assert result.returncode == 0, result.stdout + result.stderr
    reuse_validation = validation_proof == "current"
    assert '"source_verified": true' in result.stdout
    assert not (workspace / "output/input_generation/tmp/task_meta_shards/1.json").exists()
    _forbid_format_and_validation(fake_bin)
    if not reuse_validation:
        path = fake_bin / "python"
        path.write_text(path.read_text().replace(
            "*/validate_cds_gff_mapping.py|*/validate_longest_cds_selection.py) exit 92 ;;", ""))
    worker_env = _core_env(workspace, input_dir, fake_bin, "array_worker", 1)
    worker_env.update(common)
    result = subprocess.run(["bash", str(CORE_PATH)], cwd=REPO_ROOT, env=worker_env,
                            capture_output=True, text=True, timeout=180)
    assert result.returncode == 0, result.stdout + result.stderr
    assert ('"validation": true' if reuse_validation else '"validation": false') in result.stdout
    assert "Reused verified input formatting" in result.stdout
    assert ("Reused verified CDS/GFF validation" in result.stdout) == reuse_validation
    if not reuse_validation:
        assert "Validate formatted species input" in result.stdout
    provenance = json.loads((workspace / "output/input_generation/artifact_provenance/busco.Arabidopsis_thaliana.json").read_text())
    assert provenance["parameters"]["busco_lineage_resolved"] == "embryophyta_odb12"
    assert source_plan.read_bytes() == source_bytes
    root = workspace / "output/input_generation"
    summary = next(csv.DictReader((root / "tmp/species_summary_shards/1.tsv").open(), delimiter="\t"))
    assert summary["cds_output_path"].startswith(str(root))
    assert (root / "tmp/task_plan.json.completed/1.json").is_file()


def test_array_invalid_validation_checkpoint_reruns_validation(tmp_path):
    input_dir = _write_direct_species_fixture(tmp_path)
    workspace = tmp_path / "invalid_validation_workspace"
    _write_minimal_ete_taxonomy_db(workspace)
    _write_runtime_busco_dataset(workspace)
    fake_bin = _install_fake_toolchain(tmp_path)
    _run_core(workspace, input_dir, fake_bin, "array_prepare")
    _run_core(workspace, input_dir, fake_bin, "array_worker", 1)
    path = workspace / "output/input_generation/tmp/stage_checkpoints/validate.Arabidopsis_thaliana.json"
    path.write_text("{}\n")
    _forbid_format_and_validation(fake_bin)
    env = _core_env(workspace, input_dir, fake_bin, "array_worker", 1)
    env.update(overwrite="0")
    result = subprocess.run(["bash", str(CORE_PATH)], cwd=REPO_ROOT, env=env,
                            capture_output=True, text=True, timeout=180)
    assert result.returncode != 0
    assert "Reused verified input formatting" in result.stdout
    assert "Reused verified CDS/GFF validation" not in result.stdout


def test_array_busco_timeout_leaves_worker_retryable(tmp_path):
    input_dir = _write_direct_species_fixture(tmp_path)
    workspace = tmp_path / "timed_array_workspace"
    _write_minimal_ete_taxonomy_db(workspace)
    _write_runtime_busco_dataset(workspace)
    fake_bin = _install_fake_toolchain(tmp_path)
    busco = fake_bin / "busco"
    busco.write_text(
        busco.read_text().replace(
            "import os\n", 'import os\nimport time\nif os.environ.get("GG_TEST_SLEEP_BUSCO"):\n    time.sleep(5)\n'
        ),
        encoding="utf-8",
    )
    prepare_env = _core_env(workspace, input_dir, fake_bin, "array_prepare")
    prepare_env["busco_timeout_seconds"] = "1"
    prepared = subprocess.run(["bash", str(CORE_PATH)], cwd=REPO_ROOT, env=prepare_env,
                              capture_output=True, text=True, timeout=180)
    assert prepared.returncode == 0, prepared.stdout + prepared.stderr
    worker_env = _core_env(workspace, input_dir, fake_bin, "array_worker", 1)
    worker_env["busco_timeout_seconds"] = "1"
    worker_env["GG_TEST_SLEEP_BUSCO"] = "1"
    failed = subprocess.run(["bash", str(CORE_PATH)], cwd=REPO_ROOT, env=worker_env,
                            capture_output=True, text=True, timeout=180)
    assert failed.returncode != 0
    receipt = workspace / "output/input_generation/tmp/task_plan.json.completed/1.json"
    assert not receipt.exists()
    del worker_env["GG_TEST_SLEEP_BUSCO"]
    resumed = subprocess.run(["bash", str(CORE_PATH)], cwd=REPO_ROOT, env=worker_env,
                             capture_output=True, text=True, timeout=180)
    assert resumed.returncode == 0, resumed.stdout + resumed.stderr
    assert receipt.exists()


def test_failed_final_shared_stage_preserves_canonical_tables_and_frozen_species(tmp_path):
    input_dir = _write_direct_species_fixture(tmp_path)
    workspace = tmp_path / "finalize_failure_workspace"
    _write_minimal_ete_taxonomy_db(workspace)
    _write_runtime_busco_dataset(workspace)
    manifest = _write_tsv_download_manifest(workspace, input_dir)
    fake_bin = _install_fake_toolchain(tmp_path)
    rscript = fake_bin / "Rscript"
    rscript.write_text(rscript.read_text().replace("import sys\n", 'import sys\nimport os\nif os.environ.get("GG_TEST_FAIL_SUMMARY"):\n    raise SystemExit(47)\n'))
    _run_core(workspace, None, fake_bin, "array_prepare")
    # Worker and finalize must not rediscover/reload this now-invalid manifest.
    manifest.write_text("changed external source\n")
    _run_core(workspace, None, fake_bin, "array_worker", "01")
    _run_core(workspace, None, fake_bin, "array_worker", 2)
    root = workspace / "output" / "input_generation"
    assert (root / "tmp" / "task_plan.json.completed" / "1.json").is_file()
    assert not (root / "tmp" / "task_plan.json.completed" / "01.json").exists()
    summary = root / "gg_input_generation_species.tsv"
    resolved = root / "download_plan.resolved.tsv"
    summary.write_text("previous summary\n")
    resolved.write_text("previous manifest\n")
    env = _core_env(workspace, None, fake_bin, "array_finalize")
    env["GG_TEST_FAIL_SUMMARY"] = "1"
    failed = subprocess.run(["bash", str(CORE_PATH)], cwd=REPO_ROOT, env=env,
                            capture_output=True, text=True, timeout=180)
    assert failed.returncode != 0
    assert summary.read_text() == "previous summary\n"
    assert resolved.read_text() == "previous manifest\n"
    frozen = Path(str(root / "tmp" / "task_plan.json") + ".manifest.tsv")
    assert len(_read_tsv_rows(frozen)) == 2
    _run_core(workspace, None, fake_bin, "array_finalize")
    assert len(_read_tsv_rows(summary)) == 2
    assert len(_read_tsv_rows(resolved)) == 2


def test_busco_failure_keeps_native_empty_predictions_and_exit_status(tmp_path):
    input_dir = _write_direct_species_fixture(tmp_path)
    workspace = tmp_path / 'failed_busco_workspace'
    _write_minimal_ete_taxonomy_db(workspace)
    _write_runtime_busco_dataset(workspace)
    fake_bin = _install_fake_toolchain(tmp_path)
    _run_core(workspace, input_dir, fake_bin, 'array_prepare')
    _write_text(fake_bin / 'busco', '#!/bin/bash\n'
                'mkdir -p busco_tmp/run_eukaryota_odb12/metaeuk_output/initial_results\n'
                ': > busco_tmp/run_eukaryota_odb12/metaeuk_output/initial_results/input.fasta.fas\n'
                'exit 37\n', mode=0o755)
    env = _core_env(workspace, input_dir, fake_bin, 'array_worker', 1)
    result = subprocess.run(['bash', str(CORE_PATH)], cwd=REPO_ROOT, env=env,
                            capture_output=True, text=True, timeout=180)
    assert result.returncode == 37, result.stdout + result.stderr
    root = workspace / 'output/input_generation'
    records = list(root.glob('tmp/busco.*/failure-context.json'))
    assert len(records) == 1
    context = json.loads(records[0].read_text())
    assert context['status'] == 'failed' and context['exit_code'] == 37
    assert context['mode'] == 'transcriptome'
    assert any(row['path'] == 'input.fasta.gz' and row['size'] > 0 and not row['symlink']
               for row in context['files'])
    with gzip.open(records[0].parent / 'input.fasta.gz', 'rb') as handle:
        assert handle.read().startswith(b'>')
    assert any(row['path'].endswith('.fas') and row['size'] == 0 for row in context['files'])
    assert 'complete_percent' not in context
    assert not list((root / 'species_cds_busco_short').glob('*.txt'))
    assert not (root / 'tmp/task_plan.json.completed/1.json').exists()
