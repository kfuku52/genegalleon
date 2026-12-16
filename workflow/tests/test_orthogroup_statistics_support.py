import sys
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations
from pathlib import Path

import pytest

MODULE_PATH = Path(__file__).resolve().parents[1] / "support" / "orthogroup_statistics.py"


def load_module():
    spec = spec_from_file_location("orthogroup_statistics_support_test", MODULE_PATH)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def load_target_module():
    from nwkit import tool_trees
    return tool_trees


@pytest.mark.parametrize("marker", ["[&R]", "[&U]", "  [&r]  ", "[&R][&R]"])
@pytest.mark.parametrize("from_file", [False, True])
def test_statistics_reads_rooting_declarations_without_changing_tree_or_source(tmp_path, marker, from_file):
    module = load_module()
    text = '(("tip[&R]":0.123456789,B:2)inner:3[&&NHX:age=4:note=kept],C:4)root;'
    original = marker + text
    path = tmp_path / "species_tree.nwk"
    path.write_text(original)
    tree = module.new_tree(str(path) if from_file else original, format=1)
    reference = module.new_tree(text, format=1)

    def signature(candidate):
        return [(node.name, dict(node.props), tuple(leaf.name for leaf in node.leaves()))
                for node in candidate.traverse()]

    assert signature(tree) == signature(reference)
    assert path.read_text() == original


def test_statistics_rejects_conflicting_rooting_declarations():
    module = load_module()
    with pytest.raises(ValueError, match="Conflicting"):
        module.new_tree("[&R][&U](A:1,B:2)root;", format=1)


def test_statistics_does_not_strip_unrecognized_tree_annotations():
    module = load_module()
    with pytest.raises(module.NewickError):
        module.new_tree("[&not_rooted](A:1,B:2)root;", format=1)


@pytest.mark.parametrize("identifiers", [("001", "1"), ("NA", "NULL", "nan")])
def test_gff_gene_traits_preserve_literal_identifiers(tmp_path, identifiers):
    import pandas as pd

    module = load_module()
    path = tmp_path / "gff.tsv"
    path.write_text("gene_id\tfeature_size\tnum_intron\tscore\n" + "".join(
        f"{name}\t{6 + i}\t{i}\tNA\n" for i, name in enumerate(identifiers)))
    traits = module.load_gff_gene_traits(path)
    merged = pd.DataFrame({"node_name": list(identifiers)}).merge(
        traits, on="node_name", how="left", validate="one_to_one")
    assert merged["node_name"].tolist() == list(identifiers)
    assert merged["num_intron"].tolist() == list(range(len(identifiers)))
    assert merged["intron_feature_size"].tolist() == list(range(6, 6 + len(identifiers)))
    assert merged["score"].isna().all()
    assert pd.api.types.is_integer_dtype(traits["num_intron"])


@pytest.mark.parametrize("identifier", ["001", "NA", ""])
def test_gff_join_rejects_duplicate_literal_gene_rows(tmp_path, identifier):
    module = load_module()
    path = tmp_path / "gff.tsv"
    path.write_text(f"gene_id\tnum_intron\n{identifier}\t0\n{identifier}\t1\n")
    with pytest.raises(ValueError, match="unique before branch join"):
        module.load_gff_gene_traits(path)


def test_gff_gene_traits_keep_missing_fields_and_numeric_types(tmp_path):
    import pandas as pd

    module = load_module()
    path = tmp_path / "gff.tsv"
    path.write_text("gene_id\tnum_intron\tscore\n\t0\tNA\nGenus_species_gene1\t\t1.5\n")
    traits = module.load_gff_gene_traits(path)
    assert pd.isna(traits.loc[0, "node_name"])
    assert pd.isna(traits.loc[1, "num_intron"])
    assert traits.loc[0, "num_intron"] == 0
    assert pd.isna(traits.loc[0, "score"])
    assert traits.loc[1, "score"] == 1.5
    assert pd.api.types.is_float_dtype(traits["num_intron"])
    assert pd.api.types.is_float_dtype(traits["score"])


def test_dating_summary_keeps_conditional_interpretation_and_failed_interval(tmp_path):
    import json

    path = tmp_path / "dating.log.txt"
    path.write_text(
        json.dumps(
            {
                "schema": "nwkit-radte-run-v1",
                "status": "complete",
                "method": "sequence-empirical-bayes-map",
                "sequence_model": {"model": "gy94"},
                "uncertainty": "unavailable-strict-clock-limit",
                "interval_level": 0.95,
                "experimental_native_estimator": True,
                "diagnostics": ["estimated_zero_rate_variance"],
            }
        )
    )
    module = load_module()
    stats = module.read_dating_stats(path)
    assert stats["dating_method"] == "nwkit:sequence-empirical-bayes-map"
    assert stats["dating_sequence_model"] == "gy94"
    assert stats["dating_uncertainty"] == "unavailable-strict-clock-limit"
    assert "Exploratory" in stats["dating_interpretation"]
    assert "General coverage is not established" in stats["dating_interpretation"]
    assert stats["dating_diagnostics"] == "estimated_zero_rate_variance"
    manifest = json.loads(path.read_text())
    manifest["uncertainty"] = "conditional-profile-calibration-limited"
    path.write_text(json.dumps(manifest))
    stats = module.read_dating_stats(path)
    assert "fitted substitution model" in stats["dating_interpretation"]
    assert stats["dating_uncertainty"] == "conditional-profile-calibration-limited"
    path.write_text('{"schema":"nwkit-radte-run-v1","status":"failed"}')
    with pytest.raises(ValueError, match="Invalid NWKIT"):
        module.read_dating_stats(path)
    path.write_text("legacy-calibrated-node-log\n")
    assert module.read_dating_stats(path) == {"dating_method": "legacy-calibrated-node-log"}


def add_branch_ids(tree):
    for branch_id, node in enumerate(tree.traverse()):
        node.add_prop("branch_id", branch_id)
    return tree


def test_canonical_split_matches_size_then_lexicographic_definition_in_both_orientations():
    module = load_module()
    tips = ('AA', 'a', 'gene.1', 'gene_001', 'NA', 'None', 'ä')
    all_tips = frozenset(tips)
    for count in range(len(tips) + 1):
        for selected in combinations(tips, count):
            side = frozenset(selected)
            other = all_tips - side
            choices = [(len(part), tuple(sorted(part))) for part in (side, other)]
            expected = None if min(len(side), len(other)) < 2 else min(choices)[1]
            assert module._canonical_internal_split(selected, all_tips) == expected
            assert module._canonical_internal_split(other, all_tips) == expected


def test_canonical_split_retains_behavior_for_tips_outside_catalog():
    module = load_module()
    all_tips = frozenset(['a', 'b', 'c', 'd'])
    assert module._canonical_internal_split(['outside_y', 'outside_x'], all_tips) == ('outside_x', 'outside_y')
    assert module._canonical_internal_split(['outside_y', 'a', 'outside_x'], all_tips) == ('a', 'outside_x', 'outside_y')


@pytest.mark.parametrize('name', [None, ''])
def test_support_mapping_rejects_missing_leaf_name(name):
    module = load_module()
    tree = module.ete4.PhyloTree()
    tree.add_child(name='a')
    tree.add_child(name=name)
    add_branch_ids(tree)
    with pytest.raises(ValueError, match='empty leaf label'):
        module.map_internal_support_by_split(tree, tree, require_support=True)


def test_literal_none_leaf_label_is_retained():
    module = load_module()
    tree = module.new_tree('((None,a),(NA,b));', format=1)
    tips, _descendants = module._tree_descendant_tip_sets(tree)
    assert tips == frozenset(['None', 'a', 'NA', 'b'])


def test_species_mapping_clone_handles_observed_deep_tree_without_recursion():
    module = load_module()
    source = module.ete4.PhyloTree()
    spine = source
    leaf_count = 0
    for depth in range(199):
        spine.add_child(
            name=f"gene_{leaf_count}:Species_{depth % 17}",
            dist=float((depth % 7) + 1),
            support=0.75,
        )
        leaf_count += 1
        spine = spine.add_child(name=f"node_{depth}", dist=0.5, support=0.9)
    while leaf_count < 804:
        spine.add_child(
            name=f"gene_{leaf_count}:Species_{leaf_count % 17}",
            dist=1.0,
            support=0.8,
        )
        leaf_count += 1

    cloned = module.clone_tree_for_species_mapping(source)
    source_nodes = list(source.traverse())
    cloned_nodes = list(cloned.traverse())

    assert cloned is not source
    assert len(list(cloned.leaves())) == 804
    assert len(cloned_nodes) == len(source_nodes)
    assert [len(node.get_children()) for node in cloned_nodes] == [len(node.get_children()) for node in source_nodes]
    assert [node.name for node in cloned_nodes] == [node.name for node in source_nodes]
    assert [node.dist for node in cloned_nodes] == [node.dist for node in source_nodes]
    assert [node.support for node in cloned_nodes] == [node.support for node in source_nodes]

    next(cloned.leaves()).name = "changed:Species"
    assert next(source.leaves()).name != "changed:Species"


def test_gff_join_rejects_duplicate_gene_rows_before_multiplying_branches(tmp_path):
    module = load_module()
    path = tmp_path / "gff.tsv"
    path.write_text("gene_id\tfeature_size\tnum_intron\nGene1\t6\t0\nGene1\t9\t1\n", encoding="utf-8")
    with pytest.raises(ValueError, match="unique before branch join"):
        module.load_gff_gene_traits(path)
    path.write_text("gene_id\tfeature_size\tnum_intron\nGene1\t6\t0\n", encoding="utf-8")
    traits = module.load_gff_gene_traits(path)
    assert traits.columns.tolist() == ["node_name", "intron_feature_size", "num_intron"]
    assert traits.iloc[0]["node_name"] == "Gene1"


def test_prepared_generax_target_is_unrooted_and_preserves_tips_and_tree_length(
    tmp_path: Path,
):
    mod = load_module()
    target_mod = load_target_module()
    source = tmp_path / "generax.nwk"
    output = tmp_path / "generax.unrooted.nwk"
    source.write_text(
        "((a:1,b:2)n1:3,(c:4,(d:5,e:6)n2:7)n3:8)n0;\n",
        encoding="utf-8",
    )

    target_mod.prepare_target(source, output)
    tree = mod.new_tree(str(output), format=1)

    assert len(tree.get_children()) == 3
    assert {leaf.name for leaf in tree.leaves()} == {"a", "b", "c", "d", "e"}
    assert sum(float(node.dist) for node in tree.traverse() if not node.is_root) == pytest.approx(36)
    assert all(not str(node.name or "") for node in tree.traverse() if not node.is_leaf)


def test_maps_support_by_unrooted_split_and_preserves_legitimate_one_percent():
    mod = load_module()
    rooted = add_branch_ids(mod.new_tree("(((a:1,b:1):1,(c:1,d:1):1):1,(e:1,f:1):1);", format=1))
    # A different root representation of the same three internal splits.
    support = mod.new_unrooted_tree("((a:1,b:1)1:1,(c:1,d:1)77:1,(e:1,f:1)95:1);")

    mapped, diagnostics = mod.map_internal_support_by_split(rooted, support, support_max=100)

    assert diagnostics == {
        "internal_split_count": 3,
        "supported_split_count": 3,
        "support_min": 1.0,
        "support_max": 95.0,
        "all_support_100": False,
    }
    assert 1.0 in mapped.values()
    assert 77.0 in mapped.values()
    assert 95.0 in mapped.values()
    assert rooted.props["branch_id"] not in mapped


def test_rejects_incompatible_support_topology_instead_of_silently_dropping_values():
    mod = load_module()
    rooted = add_branch_ids(mod.new_tree("(((a,b),(c,d)),(e,f));", format=1))
    incompatible = mod.new_unrooted_tree("((a,c)80,(b,d)90,(e,f)95);")

    with pytest.raises(ValueError, match="incompatible unrooted topologies"):
        mod.map_internal_support_by_split(rooted, incompatible, support_max=100)


def test_rejects_partially_labelled_support_tree():
    mod = load_module()
    rooted = add_branch_ids(mod.new_tree("(((a,b),(c,d)),(e,f));", format=1))
    partially_labelled = mod.new_unrooted_tree("((a,b)80,(c,d),(e,f)95);")

    with pytest.raises(ValueError, match="only a subset"):
        mod.map_internal_support_by_split(rooted, partially_labelled, support_max=100)


def test_branch_statistics_keep_available_iqtree_support(tmp_path, monkeypatch):
    import pandas as pd

    mod = load_module()
    monkeypatch.chdir(tmp_path)
    genes = {letter: f"Genus_species_{letter}" for letter in "abcdef"}
    a, b, c, d, e, f = genes.values()
    rooted = tmp_path / "rooted.nwk"
    rooted.write_text(f"((({a},{b})AB,({c},{d})CD)ABCD,({e},{f})EF)Root;\n")
    iqtree = tmp_path / "iqtree.nwk"
    iqtree.write_text(f"(({a},{b})0,({c},{d}),({e},{f})97);\n")
    monkeypatch.setattr(sys, "argv", [str(MODULE_PATH), "--rooted_tree", str(rooted), "--unrooted_tree", str(iqtree)])

    mod.main()

    branches = pd.read_csv("orthogroup.branch.tsv", sep="\t")
    supports = branches.set_index("node_name")["support_unrooted"].dropna().to_dict()
    assert supports == {"AB": 0.0, "ABCD": 97.0, "EF": 97.0}
    assert branches["support_generax_ufboot"].isna().all()


def test_explicit_support_mapping_rejects_fully_unlabelled_internal_splits():
    mod = load_module()
    rooted = add_branch_ids(mod.new_tree("(((a,b),(c,d)),(e,f));", format=1))
    unlabelled = mod.new_unrooted_tree("((a,b),(c,d),(e,f));")

    with pytest.raises(ValueError, match="no explicit support labels"):
        mod.map_internal_support_by_split(
            rooted,
            unlabelled,
            support_max=100,
            require_support=True,
        )


def test_reports_all_one_hundred_without_rejecting_a_valid_distribution():
    mod = load_module()
    rooted = add_branch_ids(mod.new_tree("(((a,b),(c,d)),(e,f));", format=1))
    support = mod.new_unrooted_tree("((a,b)100,(c,d)100,(e,f)100);")

    _mapped, diagnostics = mod.map_internal_support_by_split(rooted, support, support_max=100)

    assert diagnostics["all_support_100"] is True


@pytest.mark.parametrize('newick', [
    '(NA,None);',
    '(a,b,c);',
    '((ä,NA),(None,a));',
    '(((a,b),c),(d,e,f));',
    '((((a,b)),(c,d)),(e,f));',
    '(a,(b,(c,(d,(e,(f,(g,h)))))));',
])
def test_full_support_mapping_matches_existing_split_keys_and_branch_order(newick):
    module = load_module()
    rooted = add_branch_ids(module.new_tree(newick, format=1))
    support = module.new_tree(newick, format=1)
    for node in support.traverse():
        if not module.node_is_leaf(node):
            node.support = 75.0
    _tips, legacy_nodes = module._internal_split_nodes(rooted)
    expected = {node.props['branch_id']: 75.0
                for nodes in legacy_nodes.values() for node in nodes}
    mapped, diagnostics = module.map_internal_support_by_split(rooted, support, require_support=True)
    assert list(mapped.items()) == list(expected.items())
    assert diagnostics['internal_split_count'] == len(legacy_nodes)
    assert diagnostics['supported_split_count'] == len(legacy_nodes)


def test_topology_error_preserves_lexicographic_tuple_preview():
    module = load_module()
    rooted = add_branch_ids(module.new_tree('(((a,b),(c,d)),(e,f));', format=1))
    support = module.new_unrooted_tree('((a,c)80,(b,d)90,(e,f)95);')
    with pytest.raises(ValueError) as error:
        module.map_internal_support_by_split(rooted, support)
    assert str(error.value) == (
        "Support and rooted trees have incompatible unrooted topologies: "
        "only_in_rooted=2, only_in_support=2; "
        "rooted_preview=[('a', 'b'), ('c', 'd')], "
        "support_preview=[('a', 'c'), ('b', 'd')]"
    )


def test_partial_support_error_preserves_sorted_missing_splits():
    module = load_module()
    rooted = add_branch_ids(module.new_tree('(((a,b),(c,d)),(e,f));', format=1))
    support = module.new_unrooted_tree('((a,b),(c,d)50,(e,f));')
    with pytest.raises(ValueError) as error:
        module.map_internal_support_by_split(rooted, support)
    assert str(error.value) == (
        "Support tree labels only a subset of its internal splits: "
        "supported=1, total=3, missing_preview=[('a', 'b'), ('e', 'f')]"
    )


@pytest.mark.parametrize('value', [-1.0, float('nan'), float('inf'), 100.1])
def test_support_mapping_retains_support_range_checks(value):
    module = load_module()
    rooted = add_branch_ids(module.new_tree('((a,b),(c,d));', format=1))
    support = module.new_tree('((a,b),(c,d));', format=1)
    for child in support.children:
        child.support = value
    with pytest.raises(ValueError, match='invalid support value|exceeds the expected maximum'):
        module.map_internal_support_by_split(rooted, support, support_max=100)


def test_support_mapping_retains_duplicate_root_edge_consistency_check():
    module = load_module()
    rooted = add_branch_ids(module.new_tree('((a,b),(c,d));', format=1))
    support = module.new_tree('((a,b),(c,d));', format=1)
    support.children[0].support = 80
    support.children[1].support = 90
    with pytest.raises(ValueError, match='carry different support values: \\[80.0, 90.0\\]'):
        module.map_internal_support_by_split(rooted, support)


def test_observed_intron_counts_survive_without_asr_and_merge_without_suffixes(tmp_path):
    import pandas as pd

    module = load_module()
    path = tmp_path / "gff.tsv"
    path.write_text("gene_id\tnum_intron\nA\t0\nB\t20\nC\t\n")
    traits = module.load_gff_gene_traits(path)
    assert traits.num_intron.iloc[:2].tolist() == [0, 20]
    assert pd.isna(traits.num_intron.iloc[2])
    branches = traits.assign(branch_id=[0, 1, 2])
    asr = pd.DataFrame(
        {
            "branch_id": [0, 1, 2, 3],
            "node_name": ["A", "B", "C", "root"],
            "num_intron": [0, 20, None, None],
            "intron_present": [0, 1, 0.4, 0.8],
        }
    )
    merged = module.merge_asr_intron_traits(branches, asr)
    assert merged.num_intron.iloc[:2].tolist() == [0, 20]
    assert merged.num_intron.iloc[2:].isna().all()
    assert not any(c.endswith(("_x", "_y")) for c in merged.columns)
    asr.loc[1, "num_intron"] = 19
    with pytest.raises(ValueError, match="counts disagree"):
        module.merge_asr_intron_traits(branches, asr)


def test_native_dating_stats_records_actual_method(tmp_path):
    import json

    module = load_module()
    path = tmp_path / "dating.log.txt"
    path.write_text(
        json.dumps(
            dict(
                schema="nwkit-radte-run-v1",
                status="complete",
                method="sequence-empirical-bayes-map",
                sequence_model={"model": "ecmk07"},
                uncertainty="conditional-profile",
                interval_level=0.95,
            )
        )
    )
    stats = module.read_dating_stats(path)
    assert stats["dating_method"] == "nwkit:sequence-empirical-bayes-map"
    assert stats["dating_sequence_model"] == "ecmk07"
    assert stats["dating_uncertainty"] == "conditional-profile"
    path.write_text("legacy-calibrated-node-log\n")
    assert module.read_dating_stats(path) == {"dating_method": "legacy-calibrated-node-log"}


def test_mapdnds_maps_surviving_clades_and_literal_names(tmp_path):
    module = load_module()
    tree = module._ensure_branch_ids(module.new_tree("((((001:1)Extra:2,NA:1)Mid:2,Z:3)Top:1)Root;"))
    by_name = {node.name: module._get_node_label(node) for node in tree.traverse()}
    table = tmp_path / "branches.tsv"
    table.write_text("branch_id\tnode_name\tdn\tds\tomega\n"
                     "1\tNA\t0.1\t0\tNA\n0\t001\t0.2\t0.1\t2\n"
                     "3\tZ\t0.9\t0.3\t3\n2\tMid\t0.4\t0.2\t2\n")
    result = module.load_mapdnds_branch_table(table, tree).set_index("branch_id")
    assert result.index.tolist() == [by_name[name] for name in ("001", "NA", "Mid", "Z")]
    assert result.mapdnds_dn.tolist() == [0.2, 0.1, 0.4, 0.9]
    assert result.mapdnds_ds.tolist() == [0.1, 0, 0.2, 0.3]
    assert module.pandas.isna(result.loc[by_name["NA"], "mapdnds_omega"])
    assert result.loc[by_name["Z"], "mapdnds_omega"] == 3


@pytest.mark.parametrize("last_row,reason", [
    ("", "branch IDs"),
    ("0\tB", "branch IDs"),
    ("2\tB", "branch IDs"),
    ("1\tC", "does not match"),
])
def test_mapdnds_rejects_incompatible_branch_table(tmp_path, last_row, reason):
    module = load_module()
    tree = module._ensure_branch_ids(module.new_tree("(A:1,B:1)Root;"))
    table = tmp_path / "branches.tsv"
    row = last_row + "\t1\t1\t1\n" if last_row else ""
    table.write_text("branch_id\tnode_name\tdn\tds\tomega\n0\tA\t1\t1\t1\n" + row)
    with pytest.raises(ValueError, match=reason):
        module.load_mapdnds_branch_table(table, tree)


def test_hyphy_matches_original_tips_and_splits_after_contraction(tmp_path, monkeypatch):
    import json

    import pandas as pd

    module = load_module()
    monkeypatch.chdir(tmp_path)
    a, b, c, d, e, f = [f"Genus_species_{x}" for x in ("a.1", "b", "c", "d", "e", "f")]
    renamed = a.replace(".", "_")
    Path("root.nwk").write_text(f"((({a},{b})AB,({c},{d})CD)Left,({e},{f})Right)Root;")
    # AB was contracted. The two root edges are distinct in FitMG94 and
    # have become a single unallocatable edge in the unrooted RELAX tree.
    attrs = {name: {"original name": original, "dN": i}
             for i, (name, original) in enumerate(zip([renamed, b, c, d, e, f], [a, b, c, d, e, f], strict=True))}
    attrs.update({"Node1": {"dN": 11}, "Node2": {"dN": 12}, "Node3": {"dN": 13}})
    fit = {"branch attributes": {"0": attrs},
           "input": {"trees": {"0": f"(({e},{f})Node3,({b},{renamed},({c},{d})Node1)Node2)"}}}
    Path("fit.json").write_text(json.dumps(fit))
    del attrs["Node2"]
    fit["input"]["trees"]["0"] = f"(({e},{f})Node3,{b},{renamed},({c},{d})Node1)"
    fit["test results"] = {"p-value": 0.125}
    Path("relax.json").write_text(json.dumps({"trait": fit, "empty": {}}))
    Path("reverse.json").write_text(json.dumps({"trait_reversed": fit}))
    monkeypatch.setattr(sys, "argv", [str(MODULE_PATH), "--rooted_tree", "root.nwk",
                        "--hyphy_dnds_json", "fit.json", "--hyphy_relax_json", "relax.json",
                        "--hyphy_relax_reversed_json", "reverse.json", "--ncpu", "2"])
    module.main()
    table = pd.read_csv("orthogroup.branch.tsv", sep="\t").set_index("node_name")
    expected = {a: 0, b: 1, c: 2, d: 3, e: 4, f: 5, "CD": 11}
    assert table["hyphy_dnds_dN"].dropna().to_dict() == dict(expected, Left=12, Right=13)
    for suffix in ("", "_reversed"):
        assert table["hyphy_relax_dN_trait" + suffix].dropna().to_dict() == expected
