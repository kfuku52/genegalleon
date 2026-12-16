"""Exercise blind discovery and optional association as a GeneGalleon command."""

import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.stats import false_discovery_control

pytestmark = [pytest.mark.runtime, pytest.mark.integration]
SCRIPT = Path(__file__).resolve().parents[1] / "support" / "orthogroup_copy_number_modules.py"


@pytest.fixture
def inputs(tmp_path):
    (tmp_path / "tree").write_text("(((a:1,b:1):1,(c:1,d:1):1):1,((e:1,f:1):1,(g:1,h:1):1):1);\n")
    names = list("abcdefgh")
    counts = pd.DataFrame([[0, 0, 1, 1, 1, 1, 1, 1]] * 5 + [[2, 2, 2, 2, 8, 8, 2, 2]] * 5 + [[1] * 8], columns=names)
    counts.insert(0, "Orthogroup", [f"{i:03d}" for i in range(10)] + ["NA"])
    counts.insert(0, "besthit_0.95", ["hidden"] * 11)
    counts.to_csv(tmp_path / "counts", sep="\t", index=False)
    pd.DataFrame(dict(species=names, status=[1, 0, 0, 1, 0, 0, 1, 0])).iloc[::-1].to_csv(
        tmp_path / "traits", sep="\t", index=False
    )
    pd.DataFrame(
        dict(
            species=names,
            source_type=["genome", "transcriptome"] * 4,
            busco_complete_pct=[97, 85, 92, 95, 93, 85, 86, 90],
        )
    ).to_csv(tmp_path / "quality", sep="\t", index=False)
    return tmp_path


def invoke(path, *options, success=True):
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--copy-number", "counts", "--tree", "tree", "--outdir", "out", *options],
        cwd=path,
        text=True,
        capture_output=True,
    )
    if success:
        assert result.returncode == 0, result.stderr
    else:
        assert result.returncode != 0
    return result.stderr


TRAIT = ["--traits", "traits", "--trait", "status", "--quality", "quality", "--replicates", "199"]


def test_annotated_matrix_and_blind_discovery(inputs):
    invoke(inputs, *TRAIT)
    root = inputs / "out"
    members = pd.read_table(root / "membership.tsv", dtype=str, keep_default_na=False)
    assert members.Orthogroup.tolist() == ([f"{i:03d}" for i in range(10)] + ["NA"]) * 2
    assert members[members.Orthogroup == "NA"].module.eq("").all()
    assert members[members.channel == "presence"].module.eq("").all()
    # All varying binary rows agree exactly and project away. Two dosage clusters remain.
    assert members.module.value_counts().to_dict() == {"": 12, "dosage_0001": 5, "dosage_0002": 5}
    edges = pd.read_table(root / "edges.tsv")
    assert edges.groupby("module").size().tolist() == [14, 14]
    assert (edges.mean_increase + edges.mean_decrease <= 1 + 1e-12).all()
    observed = pd.read_table(root / "associations.tsv")
    assert observed.module.tolist() == ["dosage_0001", "dosage_0002"]
    np.testing.assert_allclose(observed.bh, false_discovery_control(observed.p))
    fixed = {name: (root / name).read_bytes() for name in ("membership.tsv", "modules.tsv", "scores.tsv", "edges.tsv")}
    for name in ("traits", "quality"):
        (inputs / name).unlink()
    matrix = inputs / "counts"
    matrix.write_text(matrix.read_text().replace("hidden", "different"))
    invoke(inputs)
    for name, value in fixed.items():
        assert (root / name).read_bytes() == value
    assert pd.read_table(root / "associations.tsv").empty


def test_no_modules_and_single_source(inputs):
    quality = inputs / "quality"
    quality.write_text(quality.read_text().replace("transcriptome", "genome"))
    invoke(inputs, *TRAIT)
    assert len(pd.read_table(inputs / "out/associations.tsv")) == 2
    invoke(inputs, *TRAIT, "--minimum", "20")
    assert pd.read_table(inputs / "out/modules.tsv").empty
    assert pd.read_table(inputs / "out/scores.tsv").columns.tolist() == ["species"]
    assert pd.read_table(inputs / "out/associations.tsv").empty


@pytest.mark.parametrize(
    "file,before,after,reason",
    [
        ("counts", "000", "001", "unique family IDs"),
        ("counts", "\t0\t", "\t0.5\t", "integer"),
        ("counts", "\ta\t", "\tunknown\t", "match all tree tips"),
        ("counts", "\ta\t", "\tb\t", "headers"),
        ("traits", "a\t1", "a\t2", "binary"),
        ("traits", "a\t1", "i\t1", "cover every tree species"),
        ("quality", "97", "101", "BUSCO"),
        ("quality", "genome", "invalid", "source_type"),
    ],
)
def test_reject_invalid_data_before_publication(inputs, file, before, after, reason):
    source = inputs / file
    source.write_text(source.read_text().replace(before, after, 1))
    dest = inputs / "out/membership.tsv"
    dest.parent.mkdir()
    dest.write_text("previous")
    assert reason in invoke(inputs, *TRAIT, success=False)
    assert dest.read_text() == "previous"


def test_incomplete_options_and_overlapping_paths(inputs):
    assert "together" in invoke(inputs, "--traits", "traits", success=False)
    dest = inputs / "out/scores.tsv"
    dest.parent.mkdir()
    dest.symlink_to(inputs / "counts")
    original = dest.read_bytes()
    invoke(inputs, success=False)
    assert dest.read_bytes() == original


def test_minimum_cross_edge_support(inputs):
    invoke(inputs, "--cut", "0.72", "--min-support", "1")
    root = inputs / "out"
    support = pd.read_table(root / "support.tsv", keep_default_na=False)
    assert len(support) == 22 and support.support.eq("NA").all()
    assert pd.read_table(root / "modules.tsv").empty
    settings = pd.read_table(root / "settings.tsv")
    assert settings.min_support.iloc[0] == 1
    assert "min_support" in invoke(inputs, "--min-support", "1.01", success=False)


@pytest.fixture
def annotations(tmp_path):
    import gzip

    groups = [f"OG{i}" for i in range(12)]
    pd.DataFrame(
        dict(Orthogroup=groups, channel="presence", variable=[True] * 11 + [False], module=["m"] * 4 + [""] * 8)
    ).to_csv(tmp_path / "membership", index=False, sep="\t")
    ids = [0, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
    pd.DataFrame(
        {
            "Orthogroup": groups,
            "besthit_0.05": [f"sp|P{i}|A{i}_REF hit" for i in ids],
            "besthit_0.95": [f"A{i}_REF annotation" for i in ids[:-2]] + ["OLD_REF gene", "A10_REF"],
        }
    ).to_csv(tmp_path / "hits", index=False, sep="\t")
    with gzip.open(tmp_path / "ref.gz", "wt") as f:
        f.write(
            "Entry\tEntry Name\tGene Ontology (biological process)\tGene Ontology (molecular function)\tGene Ontology (cellular component)\tPfam\n"
        )
        for i in range(11):
            term = "target [GO:0000001]" if i < 3 or i == 10 else "background [GO:0000002]"
            f.write(f"P{i}\tA{i}_REF\t{term}\t\t\tPF00001;\n")
    return tmp_path


def annotate_cmd(path, success=True):
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPT.with_name("annotate_copy_number_modules.py")),
            "--copy-number",
            "hits",
            "--uniprot",
            "ref.gz",
            "--membership",
            "membership",
            "--outdir",
            "report",
        ],
        cwd=path,
        text=True,
        capture_output=True,
    )
    if success:
        assert result.returncode == 0, result.stderr
    else:
        assert result.returncode != 0
    return result.stderr


def test_annotate_with_one_vote_per_accession_and_all_terms_in_bh(annotations):
    from scipy.stats import hypergeom

    annotate_cmd(annotations)
    root = annotations / "report"
    stat = pd.read_table(root / "enrichment.tsv").set_index("unit")
    assert stat.tests.tolist() == [4, 4]  # two units, two eligible terms, zero hits omitted
    assert set(stat.GO) == {"GO:0000001"}
    assert stat.at["OG", "hits"] == 4 and stat.at["protein", "hits"] == 3
    assert stat.at["OG", "universe"] == 11 and stat.at["protein", "universe"] == 10
    p = [hypergeom.sf(3, 11, 4, 4), hypergeom.sf(2, 10, 3, 3), 1.0, 1.0]
    np.testing.assert_allclose(stat.loc[["OG", "protein"], "bh"], false_discovery_control(p)[:2])
    assert stat.both_units.all()
    summary = pd.read_table(root / "functions.tsv")
    assert summary.n_both_bh05.tolist() == [1]
    catalog = pd.read_table(root / "catalog.tsv")
    assert catalog.unmapped.dropna().tolist() == ["OLD_REF"]
    assert catalog.accessions.iloc[0] == "P0" and catalog.pfam_ids.iloc[0] == "PF00001"


def test_annotation_rejects_missing_background_and_does_not_publish(annotations):
    f = annotations / "membership"
    f.write_text("\n".join(f.read_text().splitlines()[:-1]) + "\n")
    assert "full annotated catalog" in annotate_cmd(annotations, False)
    assert not (annotations / "report").exists()


def test_annotate_no_modules(annotations):
    f = annotations / "membership"
    f.write_text(f.read_text().replace("\tm\n", "\t\n"))
    annotate_cmd(annotations)
    for name in ["functions", "member_annotations", "enrichment"]:
        assert pd.read_table(annotations / f"report/{name}.tsv").empty


def test_refit_stability_does_not_change_full_membership(inputs):
    root = inputs / "out"
    invoke(inputs)
    baseline = (root / "membership.tsv").read_bytes()
    assert pd.read_table(root / "stability.tsv").empty
    invoke(inputs, "--stability-replicates", "3", "--seed", "9")
    assert (root / "membership.tsv").read_bytes() == baseline
    d = pd.read_table(root / "stability.tsv")
    assert d["repeat"].tolist() == [1, 1, 2, 2, 3, 3]
    assert d.best_jaccard.eq(1.0).all()
    assert "nonnegative stability" in invoke(inputs, "--stability-replicates", "-1", success=False)
