import numpy as np
import pandas as pd
import pytest

from spatialmibench import evaluate_labels
from spatialmibench.partitions import partition_scores


def test_reference_aligns_by_id_and_cluster_names_are_arbitrary():
    predicted = pd.Series([9, 9, 2, 2, 2], index=list("abcde"))
    reference = pd.Series(["right", "?", "left", "right", "left"], index=list("ceadb"))
    scores = evaluate_labels(predicted, reference, missing_reference=["?"])
    assert list(scores.index) == ["ARI", "AMI", "NMI"]
    assert (scores.status == "ok").all()
    np.testing.assert_allclose(scores.value, 1)
    assert scores.attrs["n_observations"] == 5
    assert scores.attrs["n_annotated"] == 4


@pytest.mark.parametrize("predicted,reference,status", [
    (["X", "Y"], None, "not_applicable"),
    (["X", "Y"], ["", None], "undefined"),
    (["-1", "Y"], [None, "A"], "incomplete_prediction"),
    (["X", "Y"], [1, 1], "ok"),
])
def test_label_eligibility(predicted, reference, status):
    result = evaluate_labels(predicted, reference)
    assert set(result.status) == {status}
    assert result.value.isna().all() == (status != "ok")


def test_mismatched_ids_or_positional_and_indexed_inputs():
    predicted = pd.Series([0, 1], index=["a", "b"])
    with pytest.raises(ValueError, match="IDs"):
        evaluate_labels(predicted, pd.Series(["A", "B"], index=["a", "c"]))
    with pytest.raises(ValueError, match="unique"):
        evaluate_labels(predicted, pd.Series(["A", "B"], index=["a", "a"]))
    with pytest.raises(ValueError, match="IDs"):
        evaluate_labels(pd.Series([1], index=[""]), pd.Series([2], index=[""]))
    with pytest.raises(ValueError, match="two indexed"):
        evaluate_labels(predicted, ["A", "B"])


def test_single_missing_reference_token_is_a_label():
    scores = evaluate_labels([0, 0, 1, 1], ["u", "u", "b", "unknown"], missing_reference="unknown")
    assert scores.attrs["n_annotated"] == 3
    np.testing.assert_allclose(scores.value, 1)


def test_coordinates_require_two_real_dimensions():
    from spatialmibench import evaluate

    predicted = pd.Series([0, 0, 1, 1])
    for coordinates in (np.ones((4, 3)), np.ones((4, 2), dtype=complex)):
        with pytest.raises(ValueError, match="physical x and y|real numeric"):
            evaluate(predicted, coordinates=pd.DataFrame(coordinates), metrics=["PAS"])


def test_geometry_and_sections_reindex_without_cross_section_edges():
    labels = pd.Series(["a"] * 3 + ["b"] * 3, index=list("abcdef"))
    frame = pd.DataFrame({"x": [0, 0, 1, 0, 0, 1], "y": [0, 1, 0, 0, 1, 0]}, index=labels.index)
    groups = pd.Series(["s1"] * 3 + ["s2"] * 3, index=labels.index)
    result = partition_scores(labels, embedding=frame, coordinates=frame.iloc[::-1], groups=groups)
    assert set(result.index) == {"PAS", "ASW_spatial", "connectedness", "Silhouette", "DB", "CH"}
    assert result["connectedness"] == 1 and result["PAS"] == 0
    assert np.isnan(result["ASW_spatial"])


def test_evaluate_supported_metrics_and_missing_inputs():
    from spatialmibench import RAW_METRICS, evaluate

    expected = {"ARI", "AMI", "NMI", "PAS", "ASW_spatial", "connectedness",
                "MarkerMoran", "MarkerGeary", "Silhouette", "DB", "CH"}
    labels = pd.Series(["A", "A", "B", "B"], index=list("abcd"))
    table = evaluate(labels, reference=labels.iloc[::-1])
    assert set(RAW_METRICS) == set(table.index) == expected
    assert set(table.index[table.status == "ok"]) == {"ARI", "AMI", "NMI"}
    assert (table.status == "not_applicable").sum() == 8
    with pytest.raises(ValueError, match="distinct metrics"):
        evaluate(labels, metrics=["other"])
    labels.iloc[-1] = "-1"
    assert evaluate(labels).status.eq("incomplete_prediction").all()


def test_marker_counts_match_log_reference_without_mutating_input():
    ad = pytest.importorskip("anndata")
    pytest.importorskip("scanpy")
    from scipy import sparse
    from spatialmibench import evaluate

    rng = np.random.default_rng(48)
    ids = pd.Index([str(i) for i in range(36)])
    labels = pd.Series(["a"] * 18 + ["b"] * 18, index=ids)
    counts = rng.poisson(np.where((labels == "a").to_numpy()[:, None] == (np.arange(9) < 5), 8., 2.))
    counts[0, :] = 0
    rna = ad.AnnData(sparse.csr_matrix(counts), obs=pd.DataFrame(index=ids))
    xy = pd.DataFrame(rng.normal(size=(36, 2)), index=ids)
    selected = ["MarkerMoran", "MarkerGeary"]
    raw = evaluate(labels, coordinates=xy, expression=rna, expression_state="counts", metrics=selected)
    normalized = rna.copy()
    normalized.X = np.log1p(counts * 1e4 / np.maximum(1, counts.sum(axis=1, keepdims=True)))
    normalized = normalized[::-1].copy()
    logged = evaluate(labels, coordinates=xy, expression=normalized,
                      expression_state="log1p_normalized", metrics=selected)
    assert raw.status.eq("ok").all()
    np.testing.assert_allclose(raw.value, logged.value, atol=1e-14)
    np.testing.assert_array_equal(rna.X.toarray(), counts)
    single = evaluate(labels.replace("b", "a"), coordinates=xy, expression=rna,
                      expression_state="counts", metrics=selected)
    assert single.status.eq("undefined").all()


def test_markers_require_rna_features():
    ad = pytest.importorskip("anndata")
    from spatialmibench import evaluate

    ids = pd.Index(["spot-a", "spot-b"])
    empty = ad.AnnData(obs=pd.DataFrame(index=ids))
    with pytest.raises(ValueError, match="nonempty full filtered RNA"):
        evaluate(pd.Series([0, 1], index=ids), coordinates=pd.DataFrame(np.eye(2), index=ids),
                 expression=empty, expression_state="counts", metrics=["MarkerMoran"])

def test_score_export_and_diagnostics():
    from spatialmibench import evaluate

    labels = pd.Series([0, 0, 1, 1])
    truth = pd.Series([0, 1, 1, 1])
    for scorer in (evaluate, evaluate_labels):
        scores = scorer(labels, reference=truth)
        assert scores.to_csv().splitlines()[0] == "metric,value,direction,status"
        assert scores.attrs["n_annotated"] == 4
        assert scores.attrs["details"].get("ARI") is None
        assert scorer(labels).attrs["details"]["ARI"] == "No reference supplied."
        previous = scorer(labels, reference=truth, detailed=True)
        pd.testing.assert_series_equal(scores.value, previous.value)
        assert previous.n_observations.eq(4).all()
    assert scores.attrs["details"] == {}
    assert evaluate(labels).attrs["details"]["PAS"] == "Requires coordinates."
    labels.iloc[0] = -1
    invalid = evaluate(labels)
    assert list(invalid.columns) == ["value", "direction", "status"]
    assert set(invalid.attrs["details"]) == set(invalid.index)
