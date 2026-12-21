"""A supplied assembly must never be attributed to a current ORF selection run."""

import gzip
import json
import subprocess
from pathlib import Path

import pytest

WORKFLOW = Path(__file__).resolve().parents[1]
VERIFY = r"""
set -eu
gg_support_dir=$1/support
gg_workspace_dir=$2
gg_workspace_output_dir=$2/output
dir_transcriptome_assembly_output=$gg_workspace_output_dir/transcriptome_assembly
transcriptome_provenance_dir=$dir_transcriptome_assembly_output/artifact_provenance
sp_ub=Test_species
file_isoform=$dir_transcriptome_assembly_output/isoforms.fa.gz
file_longestcds=$dir_transcriptome_assembly_output/cds.fa.gz
file_longestcds_transcript=$dir_transcriptome_assembly_output/transcripts.fa.gz
source "$gg_support_dir/gg_util.sh"
GG_CORE_SOURCE_ONLY=1 source "$1/core/gg_transcriptome_generation_core.sh"
orf_representative_mode=existing
run_assembly=0
run_longestcds=0
shift 2
for option; do export "$option"; done
verify_existing_transcriptome_representatives
"""


def verify(workspace, *options):
    return subprocess.run(
        ["bash", "-c", VERIFY, "verify", WORKFLOW, workspace, *options],
        text=True, capture_output=True,
    )


@pytest.fixture
def staged(tmp_path):
    folder = tmp_path / "output/transcriptome_assembly"
    folder.mkdir(parents=True)
    for name in ("isoforms", "cds", "transcripts"):
        with gzip.open(folder / f"{name}.fa.gz", "wt") as stream:
            stream.write(f">{name}\nATGAAATGA\n")
    return folder


def test_only_the_supplied_bundle_is_adopted(tmp_path, staged):
    result = verify(tmp_path)
    assert result.returncode == 0, result.stderr
    manifest, = (staged / "artifact_provenance").glob("*.json")
    data = json.loads(manifest.read_text())
    assert data["step"] == "transcriptome_existing_representatives"
    assert {item["label"] for item in data["outputs"]} == {"isoforms", "longest_cds", "longest_transcript"}
    original = manifest.read_bytes()
    assert verify(tmp_path).returncode == 0
    with gzip.open(staged / "transcripts.fa.gz", "wt") as stream:
        stream.write(">changed\nACGT\n")
    assert verify(tmp_path).returncode != 0
    assert manifest.read_bytes() == original


@pytest.mark.parametrize("option", [
    "run_assembly=1", "run_longestcds=1", "artifact_legacy_policy=stop",
    "artifact_stale_policy=rebuild", "artifact_stale_policy=reuse", "orf_catalog_rescue=on",
])
def test_existing_does_not_override_production_or_policy(tmp_path, staged, option):
    assert verify(tmp_path, option).returncode != 0
    assert not list(staged.rglob("*.json"))


@pytest.mark.parametrize("fault", ["missing", "invalid", "manifest", "report"])
def test_reject_incomplete_or_mixed_references(tmp_path, staged, fault):
    if fault == "missing":
        (staged / "transcripts.fa.gz").unlink()
    elif fault == "invalid":
        with gzip.open(staged / "cds.fa.gz", "wt") as stream:
            stream.write(">invalid\nATG*XYZ\n")
    else:
        path = staged / ("artifact_provenance/Test_species.longest_cds.json" if fault == "manifest"
                         else "orf_catalog_rescue/Test_species.tsv")
        path.parent.mkdir()
        path.write_text("keep")
    assert verify(tmp_path).returncode != 0
    assert not list(staged.rglob("*.existing_representatives.json"))
