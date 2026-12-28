"""Age sensitivity of sparse and unanchored duplication evidence."""

import json
import math
import subprocess
import sys
from itertools import combinations
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pytest

from workflow.support import wgd_age_weight as age
from workflow.support import wgd_ssd
from workflow.support.wgd_evidence import read_table


def test_orientation_contigs_and_gaps():
    def hits(order):
        return age.conserved_count([(("X", i), ("Y", j)) for i, j in enumerate(order)], 2)

    assert hits([0, 1, 2]) == hits([2, 1, 0]) == 3
    assert hits([1, 0, 2]) == 1
    assert hits([0, 1, 9]) == 0
    assert age.conserved_count([(("X", i), (str(i), i)) for i in range(3)], 3) == 0
    assert age.conserved_count([((str(i), i), ("X", i)) for i in range(3)], 3) == 0
    assert age.conserved_count([], 3) == 0


def test_species_effects_and_time_scale():
    def pair(a, b):
        t = 10 if a // 2 == b // 2 else 100
        p = math.exp(-.02 * t - .14 * (a + b))
        return dict(species_a=str(a), species_b=str(b), shared=100000, divergence_age=t,
                    conserved=round(p * 100000))

    rows = [pair(a, b) for a, b in combinations(range(6), 2)]
    rate, _ = age.fit_decay([*rows, dict(pair(0, 1), shared=1, conserved=0)], 50)
    assert rate == pytest.approx(.02, abs=2e-6)
    scaled, _ = age.fit_decay([dict(r, divergence_age=r["divergence_age"] / 1e6) for r in rows], 50)
    assert age.mean_weight(scaled, 0, 1e-4) == pytest.approx(age.mean_weight(rate, 0, 100))
    with pytest.raises(ValueError, match="identifiable"):
        age.fit_decay([dict(r, divergence_age=10) for r in rows], 50)
    with pytest.raises(ValueError, match="four genomes"):
        age.fit_decay(rows[:1], 50)
    with pytest.raises(ValueError, match="variation"):
        age.fit_decay([dict(r, conserved=0) for r in rows], 50)
    with pytest.raises(ValueError, match="No decline"):
        age.fit_decay([dict(r, conserved=100000 - r["conserved"]) for r in rows], 50)


def branch(**changes):
    return dict(dict(young=0., old=1., eligible_families=1000, block_supporting_families=5, clean_families=8,
                     replicated_tree_only=20, clean_components=4, assessment="below_threshold",
                     descendant_taxa="A,B", minimum_score=.01, minimum_blocks=3, block_assessment="below_threshold"), **changes)


def test_integrate_age_preserve_dense_and_exclude_conflicts():
    r = branch(supporting_families=300)
    assert age.score_branch(r, 0.)["age_score"] == .005
    out = age.score_branch(r, 2.)
    missing = 1 - np.exp(-2 * np.linspace(0, 1, 100001))
    assert out["age_score"] == pytest.approx((5 + 3 * missing.mean() + 20 * (missing**2).mean()) / 1000)
    assert out["age_assessment"] == "age_sensitive"
    assert out["mean_assessment"] == "supported"
    assert out["young_score"] == .005 < out["density_only_score"] < out["age_score"] < out["old_score"]
    assert age.score_branch(branch(young=1.), 1e6)["age_score"] == .028
    assert age.score_branch(branch(young=1., clean_components=2), 2.)["age_assessment"] == "localized"
    assert age.score_branch(branch(eligible_families=0), 2.)["age_assessment"] == "insufficient_families"
    assert age.score_branch(branch(eligible_families=0, assessment="missing_genome"), 2.)["age_score"] == "NA"


def test_tree_votes_need_anchor_support_and_spread():
    r = branch(young=1., block_supporting_families=1, clean_families=3, eligible_families=2000)
    assert age.score_branch(r, 6.)["age_assessment"] == "tree_dominated"
    assert age.score_branch(r, 6., min_anchor_fraction=0)["age_assessment"] == "supported"
    assert age.score_branch(dict(r, clean_families=2), 6., min_anchor_fraction=0)["age_assessment"] == "localized"
    assert age.score_branch(dict(r, old=0., young=0.), 6.)["age_assessment"] == "below_threshold"
    with pytest.raises(SystemExit):
        age.main(["--min-anchor-fraction", "nan", "--archive", "a", "--members", "b", "--counts", "c",
                  "--tree", "d", "--pairs", "e", "--output", "f"])


def test_trees_only_disjoint_projected_and_replicated():
    from nwkit.util import read_tree

    def tree(text):
        return read_tree(text, "auto", True)

    species = tree("(((A:1,C:1):1,B:2):1,D:3);")
    beds = {s: {s + x: (x, 1) for x in "xyv"} for s in "AB"}
    links = {s: ({(s + "x", s + "y"): {1}}, {}) for s in beds}
    scan = age.AgeScan(species, (beds, links), {gene: (0, 1) for bed in beds.values() for gene in bed})
    for og, nwk in [
        ("anchored", "(((Ax,Bx),(Ay,By)),D0);"),
        ("partial", "(((Ax,Bx),(Ay,Bv)),D0);"),
        ("free", "(((Ax,Bx),(Av,Bv)),D0);"),
        ("no_sister", "((Ax,Bx),(Av,Bv));"),
        ("wrong_split", "(((Ax,Av),(Bx,Bv)),D0);"),
    ]:
        g = tree(nwk)
        scan.observe(og, g, {x: x[0] for x in g.leaf_names()})
    out = {r["descendant_taxa"]: r for r in scan.evidence(age.node_ages(species), .01, 1)}
    votes = {(r["family_id"], r["replicated"]) for r in scan.tree_only_rows()}
    assert votes == {("free", 1), ("wrong_split", 0)}
    row = out["A,B,C"]
    assert row["eligible_families"] == 4
    assert row["tree_families"] == 3 and row["clean_families"] == 1
    assert row["tree_only_families"] == row["replicated_tree_only"] == 1
    assert out["B"]["tree_only_families"] == 1
    assert out["B"]["replicated_tree_only"] == 0
    assert out["A,C"]["assessment"] == "missing_genome"
    with pytest.raises(ValueError, match="ultrametric"):
        age.node_ages(tree("((A:1,B:1):1,C:4);"))


def test_stage_calibration_exception_identity_with_support_on_path():
    code = """
import sys
sys.path[:0] = ["workflow/support", "."]
from workflow.support import wgd_ssd, wgd_age_weight

assert wgd_ssd.wgd_age_weight.CalibrationUnavailable is wgd_age_weight.CalibrationUnavailable
"""
    subprocess.run([sys.executable, "-c", code], cwd=Path(__file__).resolve().parents[2], check=True)


def test_stage_calibration_native_precedence_and_modes(monkeypatch):
    from nwkit.util import read_tree

    tree = read_tree("(((A:1,B:1):3,(C:1,D:1):3):1,E:5);", "auto", True)
    members = {i: {s: f"{s}_{i}" for s in "ABCDE"} for i in range(120)}
    beds = {s: {f"{s}_{i}": (str(i//10 if s == "B" else i%10), i) for i in members} for s in "ABCDE"}
    # Native A matches B. The self BED for A would resemble C/D instead. E is cross-only.
    positions = [dict(species="A", gene_id=f"A_{i}", seqid=str(i//10), rank=i+1) for i in members]
    inputs = beds, dict.fromkeys("ABCD")
    plan = dict(species_tree="dated.nwk", parameters={"age_weighting": "auto"})
    fit, status = wgd_ssd.branch_calibration(plan, tree, members, positions, inputs)
    assert status["status"] == "applied"
    assert len(fit.pairs) == 6 and set(fit.metadata["log_species_effects"]) == set("ABCD")
    assert fit.pairs[0]["conserved"] == 120
    no_fit, status = wgd_ssd.branch_calibration(plan, tree, members, positions, None)
    assert no_fit is None and status["status"] == "unavailable" and "four genomes" in status["reason"]
    plan["parameters"]["age_weighting"] = "required"
    with pytest.raises(age.CalibrationUnavailable):
        wgd_ssd.branch_calibration(plan, tree, members, positions, None)
    for parameters in ({"age_weighting": "off"}, {}):
        plan["parameters"] = parameters
        assert wgd_ssd.branch_calibration(plan, tree, members, positions, inputs) == (None, {"status": "off"})
    plan["parameters"] = {"age_weighting": "auto"}

    def invalid(*args, **kwargs):
        raise ValueError("bad input")

    monkeypatch.setattr(wgd_ssd.wgd_age_weight, "calibrate", invalid)
    with pytest.raises(ValueError, match="bad input"):
        wgd_ssd.branch_calibration(plan, tree, members, positions, inputs)


def test_cli_with_orthofinder_self_beds_and_rooted_trees(tmp_path):
    tree = tmp_path / "dated.nwk"
    tree.write_text("((A:1,B:1):3,(C:1,D:1):3);")
    pairs = tmp_path / "self.tsv"
    manifest = ["species_a\tspecies_b\tbed_a\tbed_b\tanchors"]
    members = tmp_path / "members.tsv"
    counts = tmp_path / "counts.tsv"
    genes = ["Orthogroup\tA\tB\tC\tD"]
    totals = genes.copy()
    for i in range(6):
        genes.append(f"og{i}\t" + "\t".join(f"{s}_{i}" for s in "ABCD"))
        totals.append(f"og{i}\t1\t1\t1\t1")
    for s in "ABCD":
        bed, links = tmp_path / s, tmp_path / (s + ".anchors")
        first = (0, 1, 2) if s in "AB" else (0, 1, 3)
        bed.write_text("".join(f"{int(i in first)}\t{i}\t{i+1}\t{s}_{i}\n" for i in range(6)) +
                       f"x\t0\t1\t{s}_x\ny\t0\t1\t{s}_y\n")
        links.write_text(f"###\n{s}_x\t{s}_y\n")
        manifest.append(f"{s}\t{s}\t{bed}\t{bed}\t{links}")
    pairs.write_text("\n".join(manifest))
    genes.append("event\tA_x, A_y\tB_x, B_y\tC_x\tD_y")
    totals.append("event\t2\t2\t1\t1")
    members.write_text("\n".join(genes))
    counts.write_text("\n".join(totals))
    archive = tmp_path / "archive.zip"
    with ZipFile(archive, "w") as f:
        f.writestr("trees/event_root.nwk", "(((A_x,B_x),(A_y,B_y)),(C_x,D_y));")
    output = tmp_path / "result"
    args = ["--tree", str(tree), "--members", str(members), "--counts", str(counts), "--archive", str(archive),
            "--pairs", str(pairs), "--output", str(output), "--min-shared", "6"]
    age.main(args)
    assert json.loads((output / "age_fit.json").read_text())["rooted_families"] == 1
    branches = read_table(output / "age_branches.tsv")
    assert len(branches) == 6
    r, = [b for b in branches if b["descendant_taxa"] == "A,B"]
    assert r["clean_families"] == "1" and r["replicated_tree_only"] == "0"
    pairs_out = read_table(output / "age_pairs.tsv")
    assert sorted(int(p["conserved"]) for p in pairs_out) == [0, 0, 0, 0, 6, 6]
    with pytest.raises(SystemExit):
        age.main(args)
    counts.write_text("\n".join(totals[:-1]))
    with pytest.raises(ValueError, match="unmatched"):
        age.main([*args, "--output", str(tmp_path / "other")])
