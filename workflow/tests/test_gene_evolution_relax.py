import json
import subprocess
from pathlib import Path

import pytest

CORE = Path(__file__).resolve().parents[1] / "core" / "gg_gene_evolution_core.sh"


def _combine(folder, suffix):
    text = CORE.read_text()
    start = text.index('  local combined="combined_relax_output')
    end = text.index("\n}\n", start)
    script = """
set -eu
mv_out() { mv "$1" "$2"; }
combine() {
  local reversed_mark="$1" out_json=published.json
  local -a colname_array=(species light heat)
""" + text[start:end] + """
}
combine "$1"
"""
    return subprocess.run(["bash", "-c", script, "test", suffix], cwd=folder, capture_output=True, text=True)


@pytest.mark.parametrize("suffix", ["", "_reversed"])
def test_relax_bundle_retains_trait_keys_and_empty_foregrounds(tmp_path, suffix):
    reports = {"light" + suffix: {"test results": {"p-value": 0.25}}, "heat" + suffix: {}}
    for name, data in reports.items():
        (tmp_path / f"hyphy_input_{name}.fasta.RELAX.json").write_text(json.dumps(data))
    result = _combine(tmp_path, suffix)
    assert result.returncode == 0, result.stderr
    assert json.loads((tmp_path / "published.json").read_text()) == reports


@pytest.mark.parametrize("payload", [None, "{"])
def test_relax_bundle_does_not_publish_incomplete_results(tmp_path, payload):
    (tmp_path / "published.json").write_text("old")
    (tmp_path / "hyphy_input_light.fasta.RELAX.json").write_text("{}")
    if payload is not None:
        (tmp_path / "hyphy_input_heat.fasta.RELAX.json").write_text(payload)
    assert _combine(tmp_path, "").returncode != 0
    assert (tmp_path / "published.json").read_text() == "old"
