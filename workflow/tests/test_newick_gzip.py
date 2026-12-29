"""Offline checks for GeneGalleon's Newick file boundaries."""

import csv
import gzip
import json
import os
import runpy
import sys
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock

import pytest
from ete4 import Tree

from workflow.support import hgt_species_tree
from workflow.support import mcmctree_calibration_audit as audit


@pytest.fixture
def read_constraint(monkeypatch):
    # These imports are only used for FASTA selection and split comparisons.
    monkeypatch.setitem(sys.modules, "cdskit.sequence_selection", SimpleNamespace(iter_records=None, select_records=None))
    monkeypatch.setitem(sys.modules, "nwkit.tree_features", SimpleNamespace(unrooted_splits=None))
    script = Path(hgt_species_tree.__file__).with_name("species_tree_constraint.py")
    return runpy.run_path(str(script))["read_tree"]


@pytest.mark.parametrize("suffix", [".nwk", ".nwk.gz"])
def test_newick_readers_preserve_labels_and_lengths(tmp_path, read_constraint, suffix):
    path = tmp_path / ("tree" + suffix)
    data = "(('A one':0.125,B_β:2)0042:3,003:4)Root;\n".encode()
    path.write_bytes(gzip.compress(data) if suffix.endswith(".gz") else data)

    constraint, tips = read_constraint(str(path))
    assert tips == {"A one", "B_β", "003"}
    assert constraint.root.name == "Root"
    assert constraint.root[0].confidence == 42
    tree = hgt_species_tree.read_species_tree(path)
    assert [node.name for node in tree.find_clades()] == ["Root", "0042", "A one", "B_β", "003"]
    assert tree.root[0].confidence is None
    for parsed in (constraint, tree):
        assert [tip.branch_length for tip in parsed.get_terminals()] == [0.125, 2, 4]


def test_compressed_trees_still_validate_names(tmp_path, read_constraint):
    path = tmp_path / "tree.newick.gz"
    path.write_bytes(gzip.compress(b"(A,A);"))
    with pytest.raises(ValueError, match="Duplicate tree tips"):
        read_constraint(path)
    path.write_bytes(gzip.compress(b"('A B',A_B);"))
    with pytest.raises(ValueError, match="Ambiguous species-tree label"):
        hgt_species_tree.read_species_tree(str(path))


def test_gzip_suffix_requires_complete_compressed_data(tmp_path, read_constraint):
    path = tmp_path / "tree.nwk.gz"
    data = b"(A,B);\n"
    for read in (read_constraint, hgt_species_tree.read_species_tree):
        path.write_bytes(data)
        with pytest.raises(gzip.BadGzipFile):
            read(path)
        path.write_bytes(gzip.compress(data)[:-8])
        with pytest.raises(EOFError):
            read(path)


@pytest.mark.parametrize("source_suffix", ["", ".gz"])
@pytest.mark.parametrize("output_suffix", ["", ".gz"])
def test_calibration_audit_delegates_paths_and_hashes_stored_bytes(tmp_path, monkeypatch, source_suffix, output_suffix):
    # Stand in only for the upstream NWKIT parser and formatter.
    source = tmp_path / ("source.nwk" + source_suffix)
    data = b"(A_one:1,B_two:2);\n"
    source.write_bytes(gzip.compress(data) if source_suffix else data)
    calibration = "B(10,20,0.025,0.025)"
    record = dict(raw=calibration, type="bounded", lower=10, upper=20, lower_tail=0.025, upper_tail=0.025)
    result = f"(A_one:1,B_two:2)'{calibration}';\n"

    def read_tree(path, *args, **kwargs):
        assert Path(path).read_bytes() == source.read_bytes()
        return Tree(data.decode().strip())

    def write_tree(tree, args, **kwargs):
        assert tree.name == calibration
        args.outfile.write(result)

    reader = Mock(side_effect=read_tree)
    monkeypatch.setitem(sys.modules, "nwkit.util", SimpleNamespace(read_tree=reader, write_tree=write_tree))
    monkeypatch.setitem(sys.modules, "nwkit.time_tree", SimpleNamespace(parse_mcmctree_calibration={calibration: record}.get))
    assert list(audit.load_tree(source).leaf_names()) == ["A_one", "B_two"]
    reader.assert_called_once_with(str(source), "auto", True, quiet=True)

    snapshot = audit.inventory(source, tmp_path / "inventory")
    observed = "observed.nwk" + source_suffix
    assert Path(reader.call_args.args[0]).name == observed
    assert (snapshot / observed).read_bytes() == source.read_bytes()
    assert snapshot.name == audit.digest(source.read_bytes())

    manifest = tmp_path / "review.tsv"
    with (snapshot / "candidates.tsv").open() as handle:
        row, = csv.DictReader(handle, delimiter="\t")
    row.update(calibration=calibration, decision="accept", source_type="secondary", source_references="test study",
               interval_kind="study_posterior", dependency_groups='["test"]', node_basis="test clade",
               distribution_basis="test bounds", reviewer="test", review_note="synthetic fixture")
    manifest.write_text(audit.table_text([row]))
    report = tmp_path / "audit.json"
    output = tmp_path / ("reviewed.nwk" + output_suffix)
    audit.apply_manifest(source, manifest, output, report)
    stored = output.read_bytes()
    if output_suffix:
        with gzip.open(output, "rb") as stream:
            assert stream.read() == result.encode()
            assert stream.mtime == 0
    else:
        assert stored == result.encode()
    assert json.loads(report.read_text())["tree_sha256"] == audit.digest(stored)
    os.utime(output, (1000, 1000))
    audit.apply_manifest(source, manifest, output, report)
    assert output.read_bytes() == stored
    assert output.stat().st_mtime == 1000


@pytest.mark.parametrize("suffix", ["", ".gz"])
def test_calibration_experiment_snapshot_preserves_tree_format(tmp_path, monkeypatch, suffix):
    # Snapshotting is independent of the runner and its NWKIT scale conversions.
    monkeypatch.setitem(sys.modules, "mcmctree_calibration_audit", audit)
    monkeypatch.setitem(sys.modules, "mcmctree_chains", SimpleNamespace(paml_control_values=None))
    scale = SimpleNamespace(scale_calibration_labels=None, scale_ctl_rootage_text=None)
    monkeypatch.setitem(sys.modules, "mcmctree_time_scale", scale)
    script = Path(audit.__file__).with_name("mcmctree_calibration_experiments.py")
    snapshot_inputs = runpy.run_path(str(script))["_snapshot_inputs"]

    source = tmp_path / ("example.nwk" + suffix)
    data = b"(A:1,B:2)'B(10,20,0.025,0.025)';\n"
    source.write_bytes(gzip.compress(data) if suffix else data)
    control = tmp_path / "example.ctl"
    control.write_bytes(b"usedata = 2\n")
    sources = {"tree": source, "control": control}
    hashes = {key: audit.digest(path.read_bytes()) for key, path in sources.items()}
    inputs = tmp_path / "inputs"
    tree = snapshot_inputs(inputs, sources, hashes)
    assert tree == inputs / ("tree" + suffix)
    assert tree.read_bytes() == source.read_bytes()
    assert (inputs / "control").read_bytes() == control.read_bytes()

    source.write_bytes(b"changed")
    with pytest.raises(ValueError, match="Input changed"):
        snapshot_inputs(tmp_path / "changed", sources, hashes)
