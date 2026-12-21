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


def invoke(path, *options, success=True, catalog=False):
    source = "--annotated-counts" if catalog else "--copy-number"
    result = subprocess.run(
        [sys.executable, str(SCRIPT), source, "counts", "--tree", "tree", "--outdir", "out", *options],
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


AUDIT = ["--audit-sources", "--quality", "quality", "--replicates", "199"]


def test_source_audit_preserves_trait_outputs_and_identifiers(inputs):
    invoke(inputs, *TRAIT)
    root = inputs / "out"
    frozen = {path.name: path.read_bytes() for path in root.glob("*.tsv")}
    invoke(inputs, *TRAIT, "--audit-sources")
    for name, value in frozen.items():
        assert (root / name).read_bytes() == value
    sources = pd.read_table(root / "source_modules.tsv")
    assert sources.limited_comparison.all() and sources.contrasts.eq(4).all()
    np.testing.assert_allclose(sources.source_bh, false_discovery_control(sources.source_p))
    assert sources.conditioned_status.eq("ok").all()
    np.testing.assert_allclose(sources.conditioned_bh, false_discovery_control(sources.conditioned_p))
    pairs = pd.read_table(root / "source_pairs.tsv")
    assert pairs.genome.tolist() == list("aceg")
    assert pairs.transcriptome.tolist() == list("bdfh")
    og = pd.read_table(root / "source_ogs.tsv", dtype=str, keep_default_na=False)
    assert og.Orthogroup.tolist() == [f"{i:03d}" for i in range(10)] + ["NA"]
    strata = pd.read_table(root / "source_strata.tsv")
    assert len(strata) == 6 and strata.positive_r.isna().all() and strata.positive_pairs.eq(0).all()
    assert len(pd.read_table(root / "source_refits.tsv")) == 44
    # Changing the branch-length unit and leaving out the trait must preserve the primary screen.
    tree = inputs / "tree"
    tree.write_text(tree.read_text().replace(":1", ":100"))
    invoke(inputs, *AUDIT)
    pd.testing.assert_frame_equal(
        sources.drop(columns=sources.filter(regex="^conditioned_").columns), pd.read_table(root / "source_modules.tsv")
    )


def test_source_audit_single_source_tiny_stratum_and_no_modules(inputs):
    path = inputs / "quality"
    original = path.read_text()
    path.write_text(original.replace("transcriptome", "genome"))
    invoke(inputs, *AUDIT)
    root = inputs / "out"
    summary = pd.read_table(root / "source_modules.tsv")
    assert summary.source_p.isna().all() and summary.screen.eq("insufficient").all()
    assert summary.genome_jaccard.isna().all() and pd.read_table(root / "source_pairs.tsv").empty
    assert pd.read_table(root / "source_ogs.tsv").transcriptome_detected.isna().all()
    path.write_text(original.replace("transcriptome", "genome", 2))
    invoke(inputs, *AUDIT)
    assert pd.read_table(root / "source_modules.tsv").transcriptome_jaccard.isna().all()
    assert pd.read_table(root / "source_refits.tsv").source_type.eq("genome").all()
    invoke(inputs, *AUDIT, "--minimum", "20")
    for name in ("source_modules", "source_strata", "associations"):
        assert pd.read_table(root / f"{name}.tsv").empty


def test_source_audit_confounding_and_atomic_validation(inputs):
    quality = pd.read_table(inputs / "quality")
    quality["source_type"] = ["genome"] * 4 + ["transcriptome"] * 4
    quality["busco_complete_pct"] = [95] * 4 + [80] * 4
    quality.iloc[::-1].to_csv(inputs / "quality", sep="\t", index=False)
    invoke(inputs, *AUDIT)
    root = inputs / "out"
    summary = pd.read_table(root / "source_modules.tsv")
    assert summary.contrasts.eq(1).all() and summary.source_bh.isna().all()
    assert summary.test_status.str.contains("explained").all()
    assert "requires --quality" in invoke(inputs, "--audit-sources", success=False)
    before = (inputs / "quality").read_bytes()
    target = root / "source_pairs.tsv"
    target.unlink()
    target.symlink_to(inputs / "quality")
    invoke(inputs, *AUDIT, success=False)
    assert (inputs / "quality").read_bytes() == before


def test_source_audit_separates_sampling_gap_from_shared_dosage(tmp_path):
    names = [f"s{i:02d}" for i in range(24)]

    def balanced(tips):
        if len(tips) == 1:
            return tips[0]
        k = len(tips) // 2
        return f"({balanced(tips[:k])}:1,{balanced(tips[k:])}:1)"

    (tmp_path / "tree").write_text(balanced(names) + ";\n")
    quality = pd.DataFrame(dict(species=names, source_type=["genome", "transcriptome"] * 12, busco_complete_pct=95))
    quality.to_csv(tmp_path / "quality", sep="\t", index=False)
    data = [[0, 2] * 12] * 5 + [[1, 1, 4, 4] * 6] * 5 + [[2, 2, 2, 2, 8, 8] * 4] * 5 + [[1] * 24]
    frame = pd.DataFrame(data, columns=names)
    frame.insert(0, "Orthogroup", [f"og{i}" for i in range(len(frame))])
    frame.to_csv(tmp_path / "counts", sep="\t", index=False)
    invoke(tmp_path, *AUDIT)
    root = tmp_path / "out"
    membership = pd.read_table(root / "membership.tsv")
    key = membership[membership.channel == "dosage"].set_index("Orthogroup").module
    summary = pd.read_table(root / "source_modules.tsv").set_index("module")
    gap, shared = summary.loc[key.og0], summary.loc[key.og5]
    assert gap.screen == "coverage_and_score" and gap.transcriptome_only == 5
    assert gap.genome_jaccard == 0 and gap.source_r == pytest.approx(1)
    assert shared.screen == "no_flag" and shared.genome_jaccard == shared.transcriptome_jaccard == 1
    strata = pd.read_table(root / "source_strata.tsv")
    shared_rows = strata[(strata.module == key.og5) & (strata.source_type != "all")]
    assert shared_rows.common_pairs.tolist() == [10, 10]
    np.testing.assert_allclose(shared_rows.common_r, 1)
    assert strata[strata.module == key.og0].positive_r.isna().all()
    # No unassigned OGs means no positive background for adjustment.
    frame.iloc[:-1].to_csv(tmp_path / "counts", sep="\t", index=False)
    invoke(tmp_path, *AUDIT)
    assert pd.read_table(root / "source_strata.tsv").positive_r.isna().all()


@pytest.fixture
def catalog(inputs):
    # Species i and j are outside the tree. They still count towards the coverage threshold.
    rows = [
        ["000", 996, 1, 1, 1, 1, 0, 0, 0, 0, 0, 1000, "", "X"],
        ["NA", 16, 16, 16, 16, 1000, 16, 16, 16, 0, 0, 1112, "Y", ""],
        ["extra", 1, 1, 1, 0, 0, 0, 0, 0, 1, 1000, 1004, "Z", ""],
        ["sparse", 1000, 1, 1, 1, 0, 0, 0, 0, 0, 0, 1003, "X", ""],
        ["unknown", 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 10, "", ""],
        ["small", 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 3, "X", ""],
    ]
    columns = ["Orthogroup", *"abcdefghij", "Total", "besthit_0.05", "besthit_0.95"]
    pd.DataFrame(rows, columns=columns).to_csv(inputs / "counts", sep="\t", index=False)
    return inputs


def test_full_catalog_uncapped_and_legacy_limits(catalog):
    invoke(catalog, catalog=True)
    root = catalog / "out"
    table = pd.read_table(root / "module_catalog.tsv", dtype=str, keep_default_na=False)
    assert table.Orthogroup.tolist() == ["000", "NA", "extra"]
    assert set(table) == {"Orthogroup", *"abcdefgh", "besthit_0.05", "besthit_0.95"}
    assert table["besthit_0.05"].tolist() == ["", "Y", "Z"]
    assert table.loc[1, "e"] == "1000"
    assert pd.read_table(root / "selection.tsv").max_genes.isna().all()
    assert pd.read_table(root / "settings.tsv").dosage_top.item() == 2048
    members = pd.read_table(root / "membership.tsv", keep_default_na=False)
    assert members.loc[members.Orthogroup == "NA", "variable"].tolist() == [False, True]
    invoke(catalog, "--dosage-top", "16", "--min-percent-species-coverage", "30", catalog=True)
    members = pd.read_table(root / "membership.tsv", keep_default_na=False)
    assert not members.loc[members.Orthogroup == "NA", "variable"].any()
    assert set(members.Orthogroup) == {"000", "NA", "extra", "sparse"}
    invoke(catalog, "--max-genes", "1000", catalog=True)
    assert pd.read_table(root / "module_catalog.tsv", dtype=str).Orthogroup.tolist() == ["000"]


@pytest.mark.parametrize(
    "old,new,message",
    [
        ("1112", "1111", "Total does not match"),
        ("unknown", "000", "unique non-empty Orthogroup"),
        ("\ta\t", "\tk\t", "cover every tree species"),
        ("\ti\tj\t", "\tx y\tx_y\t", "unique non-empty catalog species"),
        ("\t996\t", "\t-1\t", "nonnegative integer"),
        ("\t996\t", "\t", "Wrong number"),
        ("besthit_", "geneid_", "besthit_"),
    ],
)
def test_invalid_catalog_before_publication(catalog, old, new, message):
    path = catalog / "counts"
    path.write_text(path.read_text().replace(old, new))
    assert message in invoke(catalog, catalog=True, success=False)
    assert not (catalog / "out").exists()


def test_reject_irreversible_filters_on_prepared_matrix(inputs):
    assert "require --annotated-counts" in invoke(inputs, "--max-genes", "1000", success=False)
    assert "dosage_top" in invoke(inputs, "--dosage-top", "17", success=False)


def test_continuous_dosage_model_is_used_in_all_refits(tmp_path):
    # Both source types have two opposite profiles entirely inside the 16-31 bin.
    names = [f"s{i:02d}" for i in range(24)]
    groups = [f"({a}:1,{b}:1)" for a, b in zip(names[::2], names[1::2], strict=True)]
    while len(groups) > 1:
        last = groups.pop() if len(groups) % 2 else None
        groups = [f"({a}:1,{b}:1)" for a, b in zip(groups[::2], groups[1::2], strict=True)]
        if last:
            groups.append(last)
    (tmp_path / "tree").write_text(groups[0] + ";\n")
    quality = pd.DataFrame(dict(species=names, source_type=["genome", "transcriptome"] * 12, busco_complete_pct=95))
    quality.to_csv(tmp_path / "quality", sep="\t", index=False)
    profile = [16, 16, 31, 31] * 6
    frame = pd.DataFrame([profile] * 5 + [profile[::-1]] * 5 + [[21] * 24], columns=names)
    frame.insert(0, "Orthogroup", [f"og{i}" for i in range(len(frame))])
    frame.to_csv(tmp_path / "counts", sep="\t", index=False)
    root = tmp_path / "out"
    invoke(tmp_path)
    assert pd.read_table(root / "modules.tsv").empty
    assert pd.read_table(root / "settings.tsv").dosage_model.item() == "ctmc"
    invoke(tmp_path, *AUDIT, "--stability-replicates", "2", "--dosage-model", "brownian")
    settings = pd.read_table(root / "settings.tsv")
    assert settings.dosage_model.item() == "brownian" and settings.dosage_top.isna().all()
    modules = pd.read_table(root / "source_modules.tsv")
    assert modules.module.tolist() == ["dosage_0001", "dosage_0002"]
    assert modules.genome_jaccard.eq(1).all() and modules.transcriptome_jaccard.eq(1).all()
    assert pd.read_table(root / "stability.tsv").best_jaccard.tolist() == [1] * 4
    edge = pd.read_table(root / "edges.tsv")
    np.testing.assert_allclose(edge.mean_increase + edge.mean_decrease, 1, atol=1e-13)
    scores = pd.read_table(root / "scores.tsv")
    x = np.log1p(profile)
    np.testing.assert_allclose(scores.dosage_0001, (x - x.mean()) / x.std())
    before = (root / "settings.tsv").read_bytes()
    err = invoke(tmp_path, "--dosage-model", "brownian", "--dosage-top", "16", success=False)
    assert "--dosage-top applies only" in err
    assert (root / "settings.tsv").read_bytes() == before


def test_hurdle_tip_refit(inputs):
    # Two variable profiles per channel survive removal of the shared direction.
    counts = pd.read_table(inputs / "counts", keep_default_na=False)
    counts.loc[5:9, "e"] = 0
    counts.loc[:4, "c"] = 4
    counts.to_csv(inputs / "counts", sep="\t", index=False)
    frame = pd.DataFrame(dict(species=list("abcdefgh"), false_negative=[0.1, 0.2] * 4))
    frame.iloc[::-1].to_csv(inputs / "errors", sep="\t", index=False)
    flags = ("--dosage-model", "hurdle", "--false-negative", "errors")
    invoke(inputs, *flags, "--stability-replicates", "2", "--audit-sources", "--quality", "quality")
    pd.testing.assert_frame_equal(pd.read_table(inputs / "out" / "observation.tsv"), frame)
    assert len(pd.read_table(inputs / "out" / "stability.tsv")) > 0
    assert "requires" in invoke(inputs, "--false-negative", "errors", success=False)
    frame.iloc[:-1].to_csv(inputs / "errors", sep="\t", index=False)
    assert "false_negative" in invoke(inputs, *flags, success=False)


def test_frozen_branch_tests(inputs):
    counts = pd.read_table(inputs / "counts", keep_default_na=False)
    counts.loc[5:9, "e"] = 0
    counts.loc[:4, "c"] = 4
    counts.to_csv(inputs / "counts", sep="\t", index=False)
    invoke(inputs, "--quality", "quality", "--evidence-replicates", "3")
    root = inputs / "out"
    modules = pd.read_table(root / "modules.tsv")
    evidence = pd.read_table(root / "evidence.tsv")
    assert modules.module.tolist() == evidence.module.tolist()
    assert len(pd.read_table(root / "shuffle.tsv")) == 6
    ex = pd.read_table(root / "expansion.tsv")
    assert not (ex.member & ex.proposed).any()
    assert len(ex) == 2 * len(counts)
    args = [
        sys.executable, str(SCRIPT.with_name("copy_number_module_branches.py")),
        "--run", "one=out", "--run", "two=out", "--tree", "tree", "--traits", "traits",
        "--trait", "status", "--quality", "quality", "--replicates", "39", "--match-sizes",
        "--common", "--outdir", "results",
    ]
    subprocess.run(args, cwd=inputs, check=True)
    path = inputs / "results" / "tests.tsv"
    table = pd.read_table(path)
    assert len(table) == 6 * len(modules)
    assert (table.maxT >= table.p).all()
    np.testing.assert_allclose(table[table.run == "one"].maxT, table[table.run == "two"].maxT)
    assert pd.read_table(inputs / "results" / "randomization.tsv").size_matches.item() == 39
    saved = path.read_bytes()
    edges = pd.read_table(root / "edges.tsv")
    edges.loc[0, "descendant_tips"] = '["wrong"]'
    edges.to_csv(root / "edges.tsv", sep="\t", index=False)
    result = subprocess.run(args, cwd=inputs, capture_output=True, text=True)
    assert result.returncode != 0 and "edge mismatch" in result.stderr
    assert path.read_bytes() == saved


def test_calibrated_busco_missing_is_replayable(inputs):
    counts = pd.read_table(inputs / "counts", keep_default_na=False)
    counts.loc[5:9, "e"] = 0
    counts.loc[:4, "c"] = 4
    counts.to_csv(inputs / "counts", sep="\t", index=False)
    frame = pd.DataFrame(dict(species=list("abcdefgh"), busco_missing_pct=[1, 9, 10, 4, 35, 0, 3, 4]))
    frame.iloc[::-1].to_csv(inputs / "missing.tsv", sep="\t", index=False)
    model = ("--dosage-model", "hurdle")
    flags = ("--fit-busco-alpha", "missing.tsv", "--calibration-folds", "3")
    opts = ("--stability-replicates", "2", "--audit-sources", "--quality", "quality")
    invoke(inputs, *model, *flags, *opts)
    out = inputs / "out"
    profile = pd.read_table(out / "alpha_profile.tsv")
    assert profile.selected.sum() == 1
    alpha = profile[profile.selected].alpha.item()
    assert alpha == profile.loc[profile.log_loss.idxmin(), "alpha"]
    table = pd.read_table(out / "observation.tsv")
    assert table.species.tolist() == frame.species.tolist()
    np.testing.assert_allclose(table.false_negative, alpha * frame.busco_missing_pct / 100)
    folds = pd.read_table(out / "alpha_folds.tsv")
    families = pd.read_table(out / "alpha_families.tsv", keep_default_na=False)
    assert families.Orthogroup.tolist() == counts.Orthogroup.tolist()
    assert folds.test_ogs.tolist() == [4, 4, 3]
    tips = pd.read_table(out / "alpha_species.tsv")
    np.testing.assert_allclose(tips.log_loss.mean(), np.average(folds.log_loss, weights=folds.test_ogs))
    saved = {k: pd.read_table(out / k) for k in ["membership.tsv", "edges.tsv", "stability.tsv", "source_modules.tsv"]}
    (inputs / "fixed.tsv").write_bytes((out / "observation.tsv").read_bytes())
    invoke(inputs, *model, "--false-negative", "fixed.tsv", *opts)
    for k, before in saved.items():
        pd.testing.assert_frame_equal(before, pd.read_table(out / k))


def test_reject_invalid_alpha_inputs(inputs):
    flags = ("--fit-busco-alpha", "missing.tsv")
    assert "requires" in invoke(inputs, *flags, success=False)
    assert "requires" in invoke(inputs, "--calibration-folds", "3", success=False)
    model = ("--dosage-model", "hurdle")
    assert "not allowed" in invoke(inputs, *model, *flags, "--false-negative", "errors", success=False)
    frame = pd.DataFrame(dict(species=list("abcdefgh"), busco_missing_pct=[2.0] * 8))
    frame.iloc[:-1].to_csv(inputs / "missing.tsv", sep="\t", index=False)
    assert "busco_missing_pct" in invoke(inputs, *model, *flags, success=False)
    frame.loc[0, "busco_missing_pct"] = 101
    frame.to_csv(inputs / "missing.tsv", sep="\t", index=False)
    assert "fractions" in invoke(inputs, *model, *flags, success=False)
    assert not (inputs / "out").exists()
