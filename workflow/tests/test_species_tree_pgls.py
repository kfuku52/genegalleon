from __future__ import annotations

import gzip
import math
import tracemalloc

import numpy
import pandas
import pytest
from scipy import sparse

from workflow.support.species_tree_pgls import (
    _aggregate_values,
    _comparison_table,
    _gene_species_map,
    _native_status,
    _parse_aggregations,
    _parse_methods,
    _prune_tree_to_family_species,
    _read_rsc_method_status,
    _read_tsv,
    aggregate_species_expression,
    read_pgls_results,
    summarize_for_stat_tree,
)


@pytest.mark.parametrize("identifier", ["001", "1", "NA", "NULL", "nan"])
def test_rsc_comparison_and_status_keep_literal_identifiers(tmp_path, identifier):
    results = tmp_path / "results.tsv"
    pandas.DataFrame([dict(tree_id=identifier, analysis_id=identifier, model_id=identifier,
                           response="NA", source_term="NULL", term="nan", term_test="coefficient",
                           p_value=float("nan"), coefficient=1.25)]).to_csv(results, sep="\t", index=False)
    parsed = read_pgls_results(results)
    assert parsed.iloc[0].tree_id == identifier
    assert parsed.iloc[0].coefficient == 1.25
    assert pandas.isna(parsed.iloc[0].p_value)
    comparison = _comparison_table(results, pandas.DataFrame())
    assert comparison.iloc[0].tree_id == identifier
    assert comparison.iloc[0].response == "NA"
    assert comparison.iloc[0].source_term == "NULL"
    assert comparison.iloc[0].term == "nan"
    status = tmp_path / "status.tsv"
    pandas.DataFrame([dict(tree_id=identifier, status="ok", reason="", n_result_rows=1)]).to_csv(status, sep="\t", index=False)
    assert _read_rsc_method_status(status, nwkit_version="test")[0]["tree_id"] == identifier


@pytest.mark.parametrize('encoding', ['utf-8', 'utf-8-sig'])
@pytest.mark.parametrize('header', ['a\ta', '"a"\ta', 'z\ta\tz\ta'])
def test_duplicate_tsv_headers_are_rejected_before_column_mangling(tmp_path, encoding, header):
    path = tmp_path / 'expression.tsv'
    path.write_text(header + '\n' + '\t'.join(['1'] * len(header.split('\t'))) + '\n', encoding=encoding)
    with pytest.raises(ValueError, match='TSV input has duplicate columns:'):
        _read_tsv(path)


@pytest.mark.parametrize('encoding', ['utf-8', 'utf-8-sig'])
@pytest.mark.parametrize('compressed', [False, True])
def test_tsv_header_preflight_keeps_quoted_columns_and_gzip_support(tmp_path, encoding, compressed):
    path = tmp_path / ('expression.tsv.gz' if compressed else 'expression.tsv')
    payload = '"leaf_name"\t"trait\tx"\t"trait""quote"\nNA\t1\t2\n'.encode(encoding)
    path.write_bytes(gzip.compress(payload) if compressed else payload)
    frame = _read_tsv(path)
    assert frame.columns.tolist() == ['leaf_name', 'trait\tx', 'trait"quote']
    assert frame.iloc[0].tolist() == ['NA', '1', '2']


def test_method_and_aggregation_selection_are_explicit():
    assert _parse_methods("all") == ["rsc", "species-nwkit"]
    assert _parse_methods("species-nwkit,rsc") == ["species-nwkit", "rsc"]
    assert _parse_aggregations("all") == ["sum", "mean", "max"]
    with pytest.raises(ValueError, match="Unknown PGLS"):
        _parse_methods("legacy")
    with pytest.raises(ValueError, match="duplicated"):
        _parse_methods("rsc,rsc")


@pytest.mark.parametrize(
    ("value_type", "values", "expected_sum", "expected_mean"),
    [
        ("identity", [2.0, 6.0], 8.0, 4.0),
        ("log", [math.log(2.0), math.log(6.0)], math.log(8.0), math.log(4.0)),
        ("log2", [1.0, math.log2(6.0)], 3.0, 2.0),
        ("log2p1", [1.0, math.log2(7.0)], 3.0, math.log2(4.5)),
    ],
)
def test_paralog_aggregation_occurs_on_linear_scale(value_type, values, expected_sum, expected_mean):
    total, _ = _aggregate_values(values, None, "sum", value_type)
    mean, _ = _aggregate_values(values, None, "mean", value_type)
    assert total == pytest.approx(expected_sum)
    assert mean == pytest.approx(expected_mean)


def test_known_standard_errors_are_propagated_for_sum_and_mean():
    total, total_se = _aggregate_values([2.0, 6.0], [0.3, 0.4], "sum", "identity")
    mean, mean_se = _aggregate_values([2.0, 6.0], [0.3, 0.4], "mean", "identity")
    assert total == 8.0
    assert total_se == pytest.approx(0.5)
    assert mean == 4.0
    assert mean_se == pytest.approx(0.25)


def test_independent_known_errors_stay_linear_memory_at_5000_paralogs():
    values = numpy.ones(5_000)
    errors = numpy.full(5_000, 0.2)
    tracemalloc.start()
    total, total_se = _aggregate_values(values, errors, "sum", "identity")
    _current, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    assert total == 5_000.0
    assert total_se == pytest.approx(math.sqrt(5_000 * 0.2**2))
    assert peak < 16 * 1024**2


def test_known_cross_paralog_covariance_is_propagated_exactly():
    offdiagonal = numpy.asarray([[0.0, 0.06], [0.06, 0.0]])
    total, total_se = _aggregate_values([2.0], [0.3], "sum", "identity")
    assert total_se == pytest.approx(0.3)
    total, total_se = _aggregate_values([2.0, 6.0], [0.3, 0.4], "sum", "identity", offdiagonal)
    mean, mean_se = _aggregate_values([2.0, 6.0], [0.3, 0.4], "mean", "identity", offdiagonal)
    assert total == 8.0
    assert total_se == pytest.approx(math.sqrt(0.37))
    assert mean == 4.0
    assert mean_se == pytest.approx(math.sqrt(0.37) / 2.0)


def test_sparse_cross_paralog_covariance_is_propagated_exactly():
    offdiagonal = sparse.csr_matrix([[0.0, 0.06], [0.06, 0.0]])
    total, total_se = _aggregate_values([2.0, 6.0], [0.3, 0.4], "sum", "identity", offdiagonal)
    assert total == 8.0
    assert total_se == pytest.approx(math.sqrt(0.37))


def test_all_zero_sparse_covariance_is_valid_above_dense_threshold():
    paralog_count = 257
    total, total_se = _aggregate_values(
        numpy.ones(paralog_count),
        numpy.zeros(paralog_count),
        "sum",
        "identity",
        sparse.csr_matrix((paralog_count, paralog_count)),
    )

    assert total == 257.0
    assert total_se == 0.0


def test_invalid_cross_paralog_covariance_is_rejected():
    with pytest.raises(ValueError, match="positive-semidefinite"):
        _aggregate_values(
            [2.0, 6.0],
            [0.3, 0.4],
            "sum",
            "identity",
            numpy.asarray([[0.0, 0.2], [0.2, 0.0]]),
        )


def test_max_aggregation_tie_uses_order_invariant_conservative_standard_error():
    forward = _aggregate_values([4.0, 4.0, 1.0], [0.2, 0.7, 0.1], "max", "identity")
    reverse = _aggregate_values([1.0, 4.0, 4.0], [0.1, 0.7, 0.2], "max", "identity")
    assert forward == pytest.approx((4.0, 0.7))
    assert reverse == pytest.approx(forward)








def test_family_species_pruning_preserves_induced_pairwise_branch_length(tmp_path):
    read_tree = pytest.importorskip("nwkit.util").read_tree

    path = tmp_path / "species.nwk"
    path.write_text("(((A:1,B:1):2,C:3):1,D:4);", encoding="utf-8")
    tree = read_tree(str(path), "auto", True)
    original_distance = tree.get_distance("A", "C")
    leaf_names = _prune_tree_to_family_species(tree, {"A_g1": "A", "C_g1": "C"})
    assert set(leaf_names) == {"A", "C"}
    assert tree.get_distance("A", "C") == pytest.approx(original_distance)


def test_species_aggregation_never_treats_paralogs_as_replicates():
    expression = pandas.DataFrame(
        {
            "leaf_name": ["A_g1", "A_g2", "A_g1", "A_g2", "B_g1", "B_g1"],
            "expression": [1.0, 3.0, 2.0, 4.0, 10.0, 12.0],
            "biological_id": ["a1", "a1", "a2", "a2", "b1", "b2"],
        }
    )
    reconciliation = pandas.DataFrame(
        {
            "node_class": ["tip", "tip", "tip"],
            "gene_name": ["A_g1", "A_g2", "B_g1"],
            "species_name": ["A", "A", "B"],
        }
    )
    outputs, audit = aggregate_species_expression(
        expression,
        reconciliation,
        ["expression"],
        ["sum", "mean"],
        value_type="identity",
        missing_policy="error",
        tree_id="OG1",
    )
    summed = outputs["sum"].set_index(["leaf_name", "biological_id"])["expression"]
    averaged = outputs["mean"].set_index(["leaf_name", "biological_id"])["expression"]
    assert summed.loc[("A", "a1")] == 4.0
    assert summed.loc[("A", "a2")] == 6.0
    assert averaged.loc[("A", "a1")] == 2.0
    assert set(audit.loc[audit["species"] == "A", "expected_paralog_count"]) == {2}


def test_species_aggregation_rejects_duplicate_gene_replicate_identity():
    expression = pandas.DataFrame(
        {
            "leaf_name": ["A_g1", "A_g1"],
            "expression": [1.0, 2.0],
        }
    )
    reconciliation = pandas.DataFrame(
        {
            "node_class": ["tip"],
            "gene_name": ["A_g1"],
            "species_name": ["A"],
        }
    )

    with pytest.raises(ValueError, match="duplicate gene/replicate identity"):
        aggregate_species_expression(
            expression,
            reconciliation,
            ["expression"],
            ["sum"],
            value_type="identity",
            missing_policy="error",
            tree_id="OG1",
        )


def test_species_aggregation_uses_declared_paralog_sampling_covariance():
    expression = pandas.DataFrame(
        {
            "leaf_name": ["A_g1", "A_g2"],
            "expression": [2.0, 6.0],
            "expression__standard_error": [0.3, 0.4],
        }
    )
    reconciliation = pandas.DataFrame(
        {
            "node_class": ["tip", "tip"],
            "gene_name": ["A_g1", "A_g2"],
            "species_name": ["A", "A"],
        }
    )
    covariance = pandas.DataFrame(
        {
            "tree_id": ["OG1"],
            "response": ["expression"],
            "gene_name_1": ["A_g2"],
            "gene_name_2": ["A_g1"],
            "sampling_covariance": [0.06],
        }
    )

    outputs, audit = aggregate_species_expression(
        expression,
        reconciliation,
        ["expression"],
        ["sum"],
        value_type="identity",
        missing_policy="error",
        tree_id="OG1",
        paralog_sampling_covariance=covariance,
    )

    assert outputs["sum"].loc[0, "expression"] == 8.0
    assert outputs["sum"].loc[0, "expression__standard_error"] == pytest.approx(math.sqrt(0.37))
    assert audit.loc[0, "paralog_covariance_mode"] == "provided"
    assert audit.loc[0, "paralog_covariance_pairs"] == 1


def test_incomplete_paralog_measurement_is_not_silently_ignored():
    expression = pandas.DataFrame(
        {
            "leaf_name": ["A_g1", "A_g2"],
            "expression": [1.0, "NA"],
            "biological_id": ["a1", "a1"],
        }
    )
    reconciliation = pandas.DataFrame(
        {
            "node_class": ["tip", "tip"],
            "gene_name": ["A_g1", "A_g2"],
            "species_name": ["A", "A"],
        }
    )
    with pytest.raises(ValueError, match="Incomplete paralog expression coverage"):
        aggregate_species_expression(
            expression,
            reconciliation,
            ["expression"],
            ["sum"],
            value_type="identity",
            missing_policy="error",
            tree_id="OG1",
        )


def test_gene_tree_paralog_absent_from_expression_is_detected():
    expression = pandas.DataFrame({"leaf_name": ["A_g1"], "expression": [1.0], "biological_id": ["a1"]})
    reconciliation = pandas.DataFrame(
        {
            "node_class": ["tip", "tip"],
            "gene_name": ["A_g1", "A_g2"],
            "species_name": ["A", "A"],
        }
    )
    with pytest.raises(ValueError, match="1/2"):
        aggregate_species_expression(
            expression,
            reconciliation,
            ["expression"],
            ["sum"],
            value_type="identity",
            missing_policy="error",
            tree_id="OG1",
        )


def test_species_comparison_summary_is_bounded_and_method_specific(tmp_path):
    comparison = tmp_path / "comparison.tsv"
    status = tmp_path / "status.tsv"
    pandas.DataFrame(
        [
            {
                "analysis_method": "species_nwkit",
                "aggregation": "sum",
                "analysis_id": "p001_size",
                "response": "expression",
                "predictor_type": "intercept",
                "term": "Intercept",
                "coefficient": 100.0,
                "standard_error": 0.01,
                "p_value": 1e-20,
                "inference_status": "ok",
                "evolution_model": "brownian",
                "n_species": 20,
            },
            {
                "analysis_method": "species_nwkit",
                "aggregation": "sum",
                "analysis_id": "failed",
                "response": "expression",
                "predictor_type": "continuous",
                "term": "bad_predictor",
                "coefficient": 50.0,
                "standard_error": 0.01,
                "p_value": 1e-25,
                "inference_status": "ok",
                "optimizer_converged": "no",
                "evolution_model": "brownian",
                "n_species": 20,
            },
            {
                "analysis_method": "species_nwkit",
                "aggregation": "sum",
                "analysis_id": "p001_size",
                "response": "expression",
                "term": "size",
                "coefficient": 2.0,
                "standard_error": 0.2,
                "p_value": 0.01,
                "inference_status": "ok",
                "evolution_model": "brownian",
                "n_species": 20,
            },
        ]
    ).to_csv(comparison, sep="\t", index=False)
    pandas.DataFrame(
        [
            {"analysis_method": "species_nwkit", "status": "ok"},
        ]
    ).to_csv(status, sep="\t", index=False)

    summary = summarize_for_stat_tree(comparison, status)
    assert summary["pgls_species_nwkit_num_ok"] == 1
    assert not any("best_" in key or "min_p_value" in key for key in summary)


def test_species_summary_counts_associations_without_minimum_p(tmp_path):
    comparison = tmp_path / "comparison.tsv"
    status = tmp_path / "status.tsv"
    pandas.DataFrame(
        [
            {
                "analysis_method": "species_nwkit",
                "aggregation": aggregation,
                "analysis_id": f"p{index}",
                "response": "expression",
                "term": "size",
                "p_value": p_value,
                "inference_status": "ok",
            }
            for index, (aggregation, p_value) in enumerate([("sum", 0.01), ("mean", 0.03), ("max", 0.2)], start=1)
        ]
    ).to_csv(comparison, sep="\t", index=False)
    pandas.DataFrame(columns=["analysis_method", "status"]).to_csv(status, sep="\t", index=False)

    summary = summarize_for_stat_tree(comparison, status)

    assert summary["pgls_species_nwkit_num_tested_associations"] == 3
    assert not any("best_" in key or "min_p_value" in key for key in summary)


def test_native_status_requires_an_estimable_association_not_only_an_intercept():
    results = pandas.DataFrame(
        [
            {
                "response": "expression",
                "predictor_type": "intercept",
                "term": "Intercept",
                "inference_status": "ok",
            },
            {
                "response": "expression",
                "predictor_type": "continuous",
                "term": "size",
                "inference_status": "ok",
                "optimizer_converged": "no",
            },
        ]
    )
    status = _native_status("OG1", "sum", "p001_size", ["expression"], results, "test")
    assert status[0]["status"] == "not_estimable"
    assert status[0]["n_result_rows"] == 2
    assert status[0]["reason"] == "nwkit_returned_no_usable_association_rows"


@pytest.mark.parametrize("tip_class", ["leaf", "tip"])
def test_gene_species_map_accepts_nwkit_and_legacy_tips(tip_class):
    rows = pandas.DataFrame({
        "node_class": ["root", "intnode", tip_class, tip_class, tip_class],
        "gene_name": ["r", "i", "A_g1", "B_g1", "B_g2"],
        "species_name": ["anc", "anc2", "A", "B", ""],
    })
    assert _gene_species_map(rows) == {"A_g1": "A", "B_g1": "B"}


def test_gene_species_map_rejects_reconciliation_without_tips():
    rows = pandas.DataFrame({"node_class": ["root"], "gene_name": ["r"], "species_name": ["anc"]})
    with pytest.raises(ValueError, match="no mapped gene tips"):
        _gene_species_map(rows)


def test_comparison_keeps_nwkit_estimand_and_workflow_description(tmp_path):
    results = tmp_path / "results.tsv"
    pandas.DataFrame([{"tree_id": "OG1", "estimand": "event-average"}]).to_csv(results, sep="\t", index=False)
    comparison = _comparison_table(results, pandas.DataFrame())
    assert comparison.iloc[0].estimand == "gene-lineage expression change per reconciled speciation event"
    assert comparison.iloc[0].nwkit_estimand == "event-average"
