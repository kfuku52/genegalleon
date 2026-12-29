import gzip
import subprocess
import sys
from pathlib import Path

import pandas
import pytest

SUPPORT_DIR = Path(__file__).resolve().parents[1] / "support"
sys.path.insert(0, str(SUPPORT_DIR))

import plot_hgt_summary as plotter  # noqa: E402

SCRIPT_PATH = SUPPORT_DIR / "plot_hgt_summary.py"


def test_cli_transfer_event_table_selects_tree_input_without_changing_overview(tmp_path, monkeypatch):
    branch = tmp_path / "branches.tsv"
    gene = tmp_path / "genes.tsv"
    event = tmp_path / "events.tsv"
    pandas.DataFrame([dict(orthogroup="OG1", branch_id=3, generax_transfer="Y@A@B")]).to_csv(branch, sep="\t", index=False)
    pandas.DataFrame(columns=["orthogroup", "gene_id"]).to_csv(gene, sep="\t", index=False)
    pandas.DataFrame([dict(event_id="OG1:3:2", orthogroup="OG1", generax_transfer="Y@C@B")]).to_csv(event, sep="\t", index=False)
    captured = {}
    monkeypatch.setattr(plotter, "plot_overview", lambda df, path: captured.update(overview=df))
    monkeypatch.setattr(plotter, "plot_taxonomy_flow", lambda **kwargs: None)
    monkeypatch.setattr(plotter, "plot_transfer_tree", lambda **kwargs: captured.update(tree=kwargs["branch_df"]))
    monkeypatch.setattr(sys, "argv", [str(SCRIPT_PATH), "--branch_tsv", str(branch), "--gene_tsv", str(gene),
                         "--transfer_event_tsv", str(event), "--overview_pdf", str(tmp_path / "overview.pdf"),
                         "--taxonomy_flow_pdf", str(tmp_path / "flow.pdf"), "--transfer_tree_pdf", str(tmp_path / "tree.pdf")])
    plotter.main()
    assert captured["overview"].iloc[0].generax_transfer == "Y@A@B"
    assert captured["tree"].iloc[0].generax_transfer == "Y@C@B"
    pandas.concat([pandas.read_csv(event, sep="\t")] * 2).to_csv(event, sep="\t", index=False)
    with pytest.raises(ValueError, match="duplicate transfer event_id"):
        plotter.main()


def test_transfer_tree_preserves_numeric_internal_branch_labels(tmp_path):
    path = tmp_path / "tree.nwk"
    path.write_text("((A:1,B:1)42:1,C:2)99;")
    tree, _, _, labels = plotter.load_species_tree_layout(str(path))
    assert labels["42"] == "42"
    assert labels["99"] == "99"
    edges = plotter.build_transfer_edge_table(pandas.DataFrame({"generax_transfer": ["Y@C@42"]}), labels)
    measured = plotter.add_transfer_distances(edges, tree, labels, 0)
    assert measured.iloc[0].mapped_to_species_tree == 1
    assert measured.iloc[0].phylogenetic_distance == 3


@pytest.mark.parametrize("label", ["0042", "1234567890123456789", "1.23456789", "1e3"])
@pytest.mark.parametrize("suffix", [".nwk", ".nwk.gz"])
def test_numeric_branch_names_are_exact_identifiers(tmp_path, label, suffix):
    from scaffold_taxonomy import recipient_species
    path = tmp_path / ("tree" + suffix)
    data = f"((A:1,B:1){label}:1,C:2)root;".encode()
    path.write_bytes(gzip.compress(data) if suffix.endswith(".gz") else data)
    tree, _, _, labels = plotter.load_species_tree_layout(str(path))
    assert labels[label] == label
    assert recipient_species(path)[label] == {"A", "B"}
    edges = plotter.build_transfer_edge_table(pandas.DataFrame({"generax_transfer": [f"Y@C@{label}"]}), labels)
    assert plotter.add_transfer_distances(edges, tree, labels, 0).iloc[0].mapped_to_species_tree == 1


@pytest.mark.parametrize("newick", ["(A,A)root;", "(A,(B,C)A)root;", "('A B',A_B)root;"])
def test_ambiguous_species_tree_labels_are_rejected(tmp_path, newick):
    path = tmp_path / "tree.nwk"
    path.write_text(newick)
    with pytest.raises(ValueError, match="Ambiguous species-tree label"):
        plotter.load_species_tree_layout(str(path))


def test_self_transfer_has_visible_loop_and_one_arrow(tmp_path, monkeypatch):
    import numpy
    from matplotlib.patches import FancyArrowPatch
    captured = []
    original = FancyArrowPatch.__init__

    def record(self, *args, **kwargs):
        if "path" in kwargs:
            captured.append(kwargs)
        original(self, *args, **kwargs)

    monkeypatch.setattr(FancyArrowPatch, "__init__", record)
    path = tmp_path / "tree.nwk"
    path.write_text("(A:1,B:1)root;")
    edges = tmp_path / "edges.tsv"
    plotter.plot_transfer_tree(pandas.DataFrame({"generax_transfer": ["Y@A@A"]}),
                              str(tmp_path / "plot.pdf"), str(path), str(edges))
    assert [item["arrowstyle"] for item in captured] == ["-|>"]
    assert all(numpy.ptp(item["path"].vertices[:, 0]) > 0 for item in captured)
    assert pandas.read_csv(edges, sep="\t").iloc[0].hgt_event_count == 1


@pytest.mark.parametrize("alpha", [plotter.DEFAULT_TRANSFER_ARROW_ALPHA, 0, 0.3, 1])
def test_full_directional_arrows_have_constant_width_and_configurable_alpha(tmp_path, monkeypatch, alpha):
    import numpy
    from matplotlib.patches import FancyArrowPatch

    captured = []
    original = FancyArrowPatch.__init__

    def record(self, *args, **kwargs):
        if "path" in kwargs:
            captured.append(kwargs)
        original(self, *args, **kwargs)

    monkeypatch.setattr(FancyArrowPatch, "__init__", record)
    tree_path = tmp_path / "tree.nwk"
    tree_path.write_text("(A:1,B:1,C:1)root;")
    frame = pandas.DataFrame({"generax_transfer": ["Y@A@B"] * 8 + ["Y@B@A"]})
    edge_path = tmp_path / "edges.tsv"
    plotter.plot_transfer_tree(frame, str(tmp_path / "plot.pdf"), str(tree_path), str(edge_path),
                              max_edges=1, arrow_alpha=alpha)
    # Exactly one full path and one linewidth per direction, including a rare reverse direction.
    assert len(captured) == 2
    assert {item["linewidth"] for item in captured} == {5.0, 0.625}
    assert all(item["alpha"] == alpha and item["arrowstyle"] == "-|>" for item in captured)
    forward, reverse = (item["path"].vertices for item in captured)
    numpy.testing.assert_allclose(forward[0], reverse[-1])
    numpy.testing.assert_allclose(forward[-1], reverse[0])
    assert not numpy.allclose(forward[1], reverse[1])  # Opposite curves preserve separate counts.
    saved = pandas.read_csv(edge_path, sep="\t")
    assert sorted(saved.hgt_event_count) == [1, 8]
    assert saved.displayed.eq(1).all()


@pytest.mark.parametrize("alpha", [-0.01, 1.01, float("nan"), float("inf")])
def test_invalid_arrow_alpha_does_not_write_outputs(tmp_path, alpha):
    out = tmp_path / "plot.pdf"
    edges = tmp_path / "edges.tsv"
    with pytest.raises(ValueError, match="finite and between 0 and 1"):
        plotter.plot_transfer_tree(pandas.DataFrame(), str(out), edges_tsv=str(edges), arrow_alpha=alpha)
    assert not out.exists() and not edges.exists()


def test_wide_transfer_arrowhead_reaches_recipient_branch(tmp_path, monkeypatch):
    import numpy
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.backends.backend_pdf import PdfPages

    tree_path = tmp_path / "tree.nwk"
    tree_path.write_text("(A:1,B:1)root;")
    tree, x_by_id, y_by_id, _ = plotter.load_species_tree_layout(str(tree_path))
    recipient = next(tip for tip in tree.get_terminals() if tip.name == "B")
    anchor = plotter.species_branch_anchors(tree, x_by_id, y_by_id)[id(recipient)]

    def check_contact(self, fig, **kwargs):
        ax = fig.axes[0]
        for line in ax.lines:
            line.set_visible(False)
        fig.set_dpi(216)
        canvas = FigureCanvasAgg(fig)
        canvas.draw()
        pixels = numpy.asarray(canvas.buffer_rgba())
        x, y = numpy.round(ax.transData.transform(anchor)).astype(int)
        y = pixels.shape[0] - 1 - y
        # At 216 dpi, two pixels allow for rounding and antialiasing at the tip.
        assert pixels[y - 2:y + 3, x - 2:x + 3, :3].min() < 230

    monkeypatch.setattr(PdfPages, "savefig", check_contact)
    plotter.plot_transfer_tree(pandas.DataFrame({"generax_transfer": ["Y@A@B"]}),
                               str(tmp_path / "tree.pdf"), str(tree_path), arrow_alpha=1)


def test_plot_hgt_summary_generates_overview_and_taxonomy_flow_pdfs(tmp_path: Path):
    branch_tsv = tmp_path / "hgt_branch_candidates.tsv"
    gene_tsv = tmp_path / "hgt_gene_candidates.tsv"
    overview_pdf = tmp_path / "hgt_branch_overview.pdf"
    flow_pdf = tmp_path / "hgt_taxonomy_flow.pdf"
    readme_md = tmp_path / "README.md"

    pandas.DataFrame(
        [
            {
                "orthogroup": "OG0001",
                "branch_id": 3,
                "candidate_gene_count": 2,
                "matched_leaf_count": 2,
                "besthit_gene_count": 2,
                "besthit_taxid_count": 0,
                "besthit_taxonomy_method": "name_heuristic",
                "besthit_same_superkingdom_fraction": 0.0,
                "besthit_lca_rank_mode": "genus_mismatch",
                "intron_support_fraction": 1.0,
                "expression_measured_fraction": 1.0,
                "clade_min_expression_pearsoncor": 0.4,
                "synteny_support_fraction": 0.5,
                "synteny_mean_support_score": 0.6,
                "contamination_incompatible_fraction": 0.0,
                "contamination_top_lca_sciname": "",
            },
            {
                "orthogroup": "OG0002",
                "branch_id": 7,
                "candidate_gene_count": 1,
                "matched_leaf_count": 1,
                "besthit_gene_count": 1,
                "besthit_taxid_count": 0,
                "besthit_taxonomy_method": "name_heuristic",
                "besthit_same_superkingdom_fraction": 1.0,
                "besthit_lca_rank_mode": "species",
                "intron_support_fraction": 0.0,
                "expression_measured_fraction": 1.0,
                "clade_min_expression_pearsoncor": 0.0,
                "synteny_support_fraction": 0.0,
                "synteny_mean_support_score": 0.0,
                "contamination_incompatible_fraction": 1.0,
                "contamination_top_lca_sciname": "Escherichia coli",
            },
        ]
    ).to_csv(branch_tsv, sep="\t", index=False)
    pandas.DataFrame(
        [
            {
                "orthogroup": "OG0001",
                "gene_id": "geneA",
                "gene_taxon": "Arabidopsis thaliana",
                "candidate_branch_count": 1,
                "candidate_branch_ids": "3",
                "besthit_accession": "P1",
                "besthit_organism": "Escherichia coli",
                "besthit_taxid": "",
                "besthit_taxonomy_method": "name_heuristic",
                "besthit_lca_rank": "genus_mismatch",
                "besthit_same_superkingdom": 0,
                "intron_supported": True,
                "expression_measured": True,
                "synteny_support_score": 0.8,
                "contamination_lca_taxid": "",
                "contamination_lca_sciname": "",
                "contamination_is_compatible_lineage": True,
            },
            {
                "orthogroup": "OG0002",
                "gene_id": "geneB",
                "gene_taxon": "Arabidopsis thaliana",
                "candidate_branch_count": 1,
                "candidate_branch_ids": "7",
                "besthit_accession": "P2",
                "besthit_organism": "Bacillus subtilis",
                "besthit_taxid": "",
                "besthit_taxonomy_method": "name_heuristic",
                "besthit_lca_rank": "genus_mismatch",
                "besthit_same_superkingdom": 0,
                "intron_supported": False,
                "expression_measured": True,
                "synteny_support_score": 0.0,
                "contamination_lca_taxid": "562",
                "contamination_lca_sciname": "Escherichia coli",
                "contamination_is_compatible_lineage": False,
            },
        ]
    ).to_csv(gene_tsv, sep="\t", index=False)

    completed = subprocess.run(
        [
            sys.executable,
            str(SCRIPT_PATH),
            "--branch_tsv",
            str(branch_tsv),
            "--gene_tsv",
            str(gene_tsv),
            "--overview_pdf",
            str(overview_pdf),
            "--taxonomy_flow_pdf",
            str(flow_pdf),
            "--flow_rank",
            "phylum",
            "--flow_max_categories",
            "8",
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    assert overview_pdf.exists() and overview_pdf.stat().st_size > 0
    assert flow_pdf.exists() and flow_pdf.stat().st_size > 0
    assert readme_md.exists()
    readme_text = readme_md.read_text(encoding="utf-8")
    assert "`Cand`" in readme_text
    assert "`TopContam`" in readme_text


def test_plot_taxonomy_flow_uses_precomputed_phylum_columns_without_taxonomy_db(tmp_path, monkeypatch):
    captured = {}

    def capture_flow_frame(count_df, left_col, right_col, max_categories):
        captured["frame"] = count_df.copy()
        return count_df

    monkeypatch.setattr(plotter, "collapse_to_top_categories", capture_flow_frame)

    gene_df = pandas.DataFrame(
        [
            {
                "gene_taxon": "Arabidopsis thaliana",
                "besthit_organism": "Escherichia coli",
                "besthit_taxid": "562",
                "recipient_phylum": "Streptophyta",
                "donor_phylum": "Pseudomonadota",
            },
            {
                "gene_taxon": "Arabidopsis thaliana",
                "besthit_organism": "Bacillus subtilis",
                "besthit_taxid": "1423",
                "recipient_phylum": "Streptophyta",
                "donor_phylum": "Bacillota",
            },
        ]
    )
    flow_pdf = tmp_path / "flow.pdf"
    plotter.plot_taxonomy_flow(
        gene_df=gene_df,
        out_pdf=str(flow_pdf),
        resolver=plotter.TaxonomyResolver(""),
        preferred_rank="phylum",
        max_categories=8,
    )

    assert flow_pdf.exists() and flow_pdf.stat().st_size > 0
    assert set(captured["frame"]["recipient_label"]) == {"Streptophyta"}
    assert set(captured["frame"]["besthit_label"]) == {"Pseudomonadota", "Bacillota"}


def test_taxonomy_flow_reuses_labels_with_nullable_taxids(tmp_path, monkeypatch):
    gene_df = pandas.DataFrame({
        "gene_taxon": ["Arabidopsis_thaliana"] * 3,
        "besthit_organism": ["Escherichia_coli"] * 3,
        "besthit_taxid": pandas.array([562, pandas.NA, 562], dtype="Int64"),
        "recipient_phylum": ["precomputed recipient"] * 3,
        "donor_phylum": ["precomputed donor"] * 3,
    }, index=[4, 4, 2])
    calls, flows = [], []
    resolve_rank_label = plotter.resolve_rank_label

    def resolve(name, taxid, resolver, rank):
        calls.append((name, taxid, rank))
        return resolve_rank_label(name, taxid, resolver, rank)

    def capture(flow, *args, **kwargs):
        flows.append(flow.copy())
        return flow

    monkeypatch.setattr(plotter, "resolve_rank_label", resolve)
    monkeypatch.setattr(plotter, "collapse_to_top_categories", capture)
    plotter.plot_taxonomy_flow(gene_df, str(tmp_path / "flow.pdf"), plotter.TaxonomyResolver(""), " Class ", 8)

    assert calls == [
        ("Arabidopsis_thaliana", None, "class"),
        ("Escherichia_coli", 562, "class"),
        ("Escherichia_coli", None, "class"),
    ]
    assert flows[0].to_dict("records") == [{
        "recipient_label": "Arabidopsis thaliana", "besthit_label": "Escherichia coli", "count": 3,
    }]


def test_plot_transfer_tree_aggregates_directed_counts_and_limits_display_edges(tmp_path: Path):
    species_tree = tmp_path / "species_tree.nwk"
    species_tree.write_text("((A:1,B:1)n1:1,(C:1,D:1)n2:1)n0;\n", encoding="utf-8")
    branch_df = pandas.DataFrame(
        [
            {"orthogroup": "OG0001", "generax_transfer": "Y@A@B"},
            {"orthogroup": "OG0002", "generax_transfer": "Y@A@B"},
            {"orthogroup": "OG0003", "generax_transfer": "Y@B@C"},
            {"orthogroup": "OG0004", "generax_transfer": "Y@n1@D"},
            {"orthogroup": "OG0005", "generax_transfer": "Y@missing@A"},
            {"orthogroup": "OG0006", "generax_transfer": "N@A@C"},
        ]
    )
    transfer_pdf = tmp_path / "plots" / "hgt_transfer_tree.pdf"
    edges_tsv = tmp_path / "plots" / "hgt_transfer_edges.tsv"

    plotter.plot_transfer_tree(
        branch_df=branch_df,
        out_pdf=str(transfer_pdf),
        species_tree_path=str(species_tree),
        edges_tsv=str(edges_tsv),
        max_edges=2,
    )

    assert transfer_pdf.exists() and transfer_pdf.stat().st_size > 0
    edges = pandas.read_csv(edges_tsv, sep="\t")
    assert edges.shape[0] == 4
    assert set(edges.columns) == set(plotter.TRANSFER_EDGE_COLUMNS)
    top_edge = edges.loc[(edges["donor_node"] == "A") & (edges["recipient_node"] == "B")].iloc[0]
    assert int(top_edge["hgt_event_count"]) == 2
    assert int(top_edge["orthogroup_count"]) == 2
    assert int(top_edge["mapped_to_species_tree"]) == 1
    assert int(edges["displayed"].sum()) == 2
    missing_edge = edges.loc[edges["donor_node"] == "missing"].iloc[0]
    assert int(missing_edge["mapped_to_species_tree"]) == 0
    assert int(missing_edge["displayed"]) == 0
    assert top_edge["phylogenetic_distance"] == 2
    assert top_edge["distance_metric"] == "branch_length"
    assert pandas.isna(missing_edge["phylogenetic_distance"])
    distant = edges.loc[edges.donor_node.eq("B")].iloc[0]
    assert distant.phylogenetic_distance == 4
    assert distant.displayed == 1
    assert distant.selection_reason == "distance"


def test_transfer_distance_topology_fallback_and_ancestor(tmp_path):
    path = tmp_path / "tree.nwk"
    path.write_text("((A,B)n1,C)n0;")
    tree, _, _, labels = plotter.load_species_tree_layout(str(path))
    frame = pandas.DataFrame({"generax_transfer": ["Y@n1@A", "Y@A@C", "Y@C@A", "Y@A@A"]})
    edges = plotter.add_transfer_distances(
        plotter.build_transfer_edge_table(frame, labels), tree, labels, 0)
    assert set(edges.distance_metric) == {"topology_edges"}
    values = {(r.donor_node, r.recipient_node): r.phylogenetic_distance for r in edges.itertuples()}
    assert values == {("n1", "A"): 1, ("A", "C"): 3, ("C", "A"): 3, ("A", "A"): 0}
    assert edges.displayed.sum() == 4


def test_species_branch_anchors_use_incoming_horizontal_segment(tmp_path):
    path = tmp_path / "tree.nwk"
    path.write_text("((A:2,B:0)n1:1,C:3)n0;")
    tree, x, y, _ = plotter.load_species_tree_layout(str(path))
    anchors = plotter.species_branch_anchors(tree, x, y)
    nodes = {c.name: c for c in tree.find_clades()}
    for parent, child in [("n0", "n1"), ("n1", "A"), ("n1", "B")]:
        p, c = id(nodes[parent]), id(nodes[child])
        assert anchors[c] == ((x[p] + x[c]) / 2, y[c])
    assert anchors[id(tree.root)] == (x[id(tree.root)] / 2, y[id(tree.root)])


def test_reciprocal_completion_and_shared_curve(tmp_path):
    path = tmp_path / "tree.nwk"
    path.write_text("(A:1,B:1,C:1)n0;")
    tree, x, y, labels = plotter.load_species_tree_layout(str(path))
    frame = pandas.DataFrame({"generax_transfer": ["Y@A@B"] * 8 + ["Y@B@A", "Y@A@C"]})
    edges = plotter.add_transfer_distances(plotter.build_transfer_edge_table(frame, labels), tree, labels, 1)
    shown = edges.loc[edges.displayed.eq(1)]
    assert len(shown) == 2
    assert shown.loc[shown.donor_node.eq("B"), "selection_reason"].iloc[0] == "reciprocal"
    groups = plotter.transfer_connections(shown)
    assert len(groups) == 1
    assert {r.recipient_node: r.hgt_event_count for r in groups[0][1]} == {"B": 8, "A": 1}
    plt, *_ = plotter.get_pyplot()
    fig, ax = plt.subplots()
    a, b = (0.1, 0.2), (0.8, 0.9)
    left, right = plotter.transfer_half_paths(ax, a, b)
    import numpy as np
    np.testing.assert_allclose(left.vertices[0], right.vertices[0])
    np.testing.assert_allclose(left.vertices[-1], a)
    np.testing.assert_allclose(right.vertices[-1], b)
    plotter.draw_species_tree(ax, tree, x, y, set())
    assert {t.get_text() for t in ax.texts} == {"A", "B", "C", "n0"}
    anchors = plotter.species_branch_anchors(tree, x, y)
    nodes = {c.name: c for c in tree.find_clades()}
    for text in ax.texts:
        node = nodes[text.get_text()]
        assert text.xy == ((x[id(node)], y[id(node)]) if node.is_terminal() else anchors[id(node)])
        assert text.get_position() == ((4, 0) if node.is_terminal() else (0, 3))
        assert text.get_fontsize() == 8
    plt.close(fig)


def test_transfer_traits_preserve_zero_unknown_and_tip_order(tmp_path):
    path = tmp_path / "traits.tsv"
    path.write_text("species\tgall\nB\t0\nA species\t1\nC\tNA\n")
    traits = plotter.read_transfer_traits(str(path))
    assert traits.loc["A_species", "gall"] == 1
    assert traits.loc["B", "gall"] == 0
    assert pandas.isna(traits.loc["C", "gall"])
    tree_path = tmp_path / "tree.nwk"
    tree_path.write_text("(A_species:1,B:1,C:1,D:1)n0;")
    tree, _, y, _ = plotter.load_species_tree_layout(str(tree_path))
    plt, *_ = plotter.get_pyplot()
    fig, ax = plt.subplots()
    plotter.draw_transfer_traits(ax, tree, y, traits)
    values = [t.get_text() for t in ax.texts][1:-1]
    assert values == ["1", "0", "NA", "NA"]
    assert all(t.get_fontsize() == 8 for t in ax.texts)
    plt.close(fig)
    plotter.plot_transfer_tree(pandas.DataFrame({"generax_transfer": ["Y@A_species@B"]}),
                              str(tmp_path / "trait_plot.pdf"), str(tree_path),
                              species_trait_path=str(path))
    assert (tmp_path / "trait_plot.pdf").stat().st_size > 0
    path.write_text("species\tgall\nA species\t1\nA_species\t0\n")
    with pytest.raises(ValueError, match="unique"):
        plotter.read_transfer_traits(str(path))


def test_trait_highlight_clades_require_every_descendant_to_be_observed_positive(tmp_path):
    tree_path = tmp_path / "tree.nwk"
    tree_path.write_text("(((A:1,B:1)0042:1,C:2)mixed:1,(D:1,E:1)unknown:1)root;")
    tree, *_ = plotter.load_species_tree_layout(str(tree_path))
    traits = pandas.DataFrame({'gall': [1, 1, 0, 1, float('nan')]}, index=['A', 'B', 'C', 'D', 'E'])
    highlighted = plotter.trait_highlight_clades(tree, traits, 'gall')
    assert {c.name for c in tree.find_clades() if id(c) in highlighted} == {'A', 'B', 'D', '0042'}
    assert plotter.trait_highlight_clades(tree, traits.drop(index='E'), 'gall') == highlighted
    with pytest.raises(ValueError, match='not found'):
        plotter.trait_highlight_clades(tree, traits, 'absent')
    with pytest.raises(ValueError, match='binary'):
        plotter.trait_highlight_clades(tree, traits.assign(gall=2), 'gall')


def test_trait_highlight_colors_tree_and_incoming_arrows_above_other_directions(tmp_path, monkeypatch):
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.colors import to_rgba
    from matplotlib.patches import FancyArrowPatch

    tree_path = tmp_path / 'tree.nwk'
    tree_path.write_text('((A:1,B:1)0042:1,C:2)root;')
    trait_path = tmp_path / 'trait.tsv'
    trait_path.write_text('species\tgall\nA\t1\nB\t1\nC\t0\n')
    captured = {}

    def capture(self, fig, **kwargs):
        ax = fig.axes[0]
        captured['labels'] = {t.get_text(): t.get_color() for t in ax.texts}
        captured['patches'] = [p for p in ax.patches if isinstance(p, FancyArrowPatch)]
        captured['branches'] = [line.get_color() for line in ax.lines]
        captured['colorbar_axes'] = len(ax.child_axes)

    monkeypatch.setattr(PdfPages, 'savefig', capture)
    data = pandas.DataFrame({'generax_transfer': ['Y@C@0042', 'Y@0042@C', 'Y@C@A', 'Y@A@C']})
    edge_path = tmp_path / 'edges.tsv'
    plotter.plot_transfer_tree(data, str(tmp_path / 'highlight.pdf'), str(tree_path), str(edge_path),
                              species_trait_path=str(trait_path), highlight_trait='gall')
    color = plotter.TRAIT_HIGHLIGHT_COLOR
    assert captured['labels']['A'] == captured['labels']['B'] == captured['labels']['0042'] == color
    assert captured['labels']['C'] != color
    assert color in captured['branches']
    patches = captured['patches']
    # Each full directional arrow inherits its recipient's color.
    positive = [p for p in patches if p.get_edgecolor() == to_rgba(color, plotter.DEFAULT_TRANSFER_ARROW_ALPHA)]
    ordinary = [p for p in patches if p.get_edgecolor() != to_rgba(color, plotter.DEFAULT_TRANSFER_ARROW_ALPHA)]
    assert len(positive) == 2 and len(ordinary) == 2
    assert all(p.get_edgecolor() == to_rgba(plotter.TRANSFER_EDGE_COLOR, plotter.DEFAULT_TRANSFER_ARROW_ALPHA)
               for p in ordinary)
    assert captured['colorbar_axes'] == 0
    assert all(p.get_alpha() == plotter.DEFAULT_TRANSFER_ARROW_ALPHA for p in patches)
    assert min(p.get_zorder() for p in positive) > max(p.get_zorder() for p in ordinary)
    assert patches[-len(positive):] == positive
    saved = pandas.read_csv(edge_path, sep='\t')
    assert saved.hgt_event_count.sum() == 4 and len(saved) == 4
    assert saved.loc[saved.recipient_node.eq('C'), 'phylogenetic_distance'].nunique() == 2
    assert saved.displayed.eq(1).all()


def test_unhighlighted_arrows_use_one_color_at_different_distances(tmp_path, monkeypatch):
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.colors import to_rgba
    from matplotlib.patches import FancyArrowPatch
    from matplotlib.text import Text

    tree_path = tmp_path / "tree.nwk"
    tree_path.write_text("((A:1,B:2)n1:3,C:10)root;")
    captured = {}

    def capture(self, fig, **kwargs):
        ax = fig.axes[0]
        captured["colors"] = {p.get_edgecolor() for p in ax.patches if isinstance(p, FancyArrowPatch)}
        captured["child_axes"] = ax.child_axes
        captured["text"] = [text.get_text() for text in fig.findobj(match=Text)]

    monkeypatch.setattr(PdfPages, "savefig", capture)
    edges = tmp_path / "edges.tsv"
    plotter.plot_transfer_tree(pandas.DataFrame({"generax_transfer": ["Y@A@B", "Y@A@C"]}),
                              str(tmp_path / "plot.pdf"), str(tree_path), str(edges))
    assert captured["colors"] == {to_rgba(plotter.TRANSFER_EDGE_COLOR, plotter.DEFAULT_TRANSFER_ARROW_ALPHA)}
    assert not captured["child_axes"]
    assert not any("Endpoint-node distance" in text or "darker blue" in text for text in captured["text"])
    saved = pandas.read_csv(edges, sep="\t")
    assert saved.phylogenetic_distance.nunique() == 2
    assert saved.hgt_event_count.sum() == 2 and saved.displayed.eq(1).all()


def test_verified_analysis_endpoints_map_edges_without_changing_generax_event_identity():
    event = dict(event_id='OG1:4:1', orthogroup='OG1', generax_transfer='Y@xml_donor@xml_recipient',
                 mapping_status='matched', analysis_donor_node='nFungi', analysis_recipient_node='0042')
    frame = pandas.DataFrame([event])
    edges = plotter.build_transfer_edge_table(frame, {'nFungi':'nFungi','0042':'0042'})
    assert edges.iloc[0]['donor_node'] == 'nFungi'
    assert edges.iloc[0]['recipient_node'] == '0042'
    assert edges.iloc[0]['mapped_to_species_tree'] == 1
    assert frame.iloc[0]['generax_transfer'] == event['generax_transfer']
    frame.loc[0,'mapping_status'] = 'unresolved'
    with pytest.raises(ValueError, match='matched event'):
        plotter.build_transfer_edge_table(frame)
