import numpy as np
import pytest

from virheat.scripts import data_prep


@pytest.mark.parametrize("method", data_prep.CLUSTER_METHODS)
def test_cluster_rows_groups_clusters_and_aligns_names(method):
    # Interleaved rows belonging to two well-separated clusters: (A1, A2) and (B1, B2)
    names = ["A1", "B1", "A2", "B2"]
    matrix = np.array([
        [0.95, 0.90, 0.05, 0.00],
        [0.05, 0.00, 0.95, 0.90],
        [0.90, 0.95, 0.00, 0.05],
        [0.00, 0.05, 0.90, 0.95],
    ], dtype=float)
    row_by_name = dict(zip(names, matrix))

    reordered, reordered_names, linkage_matrix = data_prep.cluster_rows(
        matrix, names, method=method, metric="euclidean"
    )

    assert linkage_matrix.shape == (len(names) - 1, 4)
    assert set(reordered_names) == set(names)
    # Cluster members must be contiguous regardless of which cluster comes first
    first_pair = {reordered_names[0][0], reordered_names[1][0]}
    second_pair = {reordered_names[2][0], reordered_names[3][0]}
    assert first_pair in ({"A"}, {"B"})
    assert second_pair in ({"A"}, {"B"})
    assert first_pair != second_pair
    # Every row in the reordered matrix must still match its sample name
    for row, name in zip(reordered, reordered_names):
        assert np.array_equal(row, row_by_name[name])


@pytest.mark.parametrize("metric", data_prep.CLUSTER_METRICS)
def test_cluster_rows_supported_metrics(metric):
    names = ["s1", "s2", "s3", "s4"]
    matrix = np.array([
        [0.9, 0.8, 0.1, 0.0],
        [0.1, 0.0, 0.9, 0.8],
        [0.85, 0.9, 0.05, 0.1],
        [0.05, 0.1, 0.85, 0.9],
    ], dtype=float)

    reordered, reordered_names, linkage_matrix = data_prep.cluster_rows(
        matrix, names, method="average", metric=metric
    )
    assert reordered.shape == matrix.shape
    assert len(reordered_names) == 4
    assert linkage_matrix is not None


@pytest.mark.parametrize("method", data_prep.EUCLIDEAN_ONLY_METHODS)
def test_cluster_rows_rejects_non_euclidean_for_euclidean_only_methods(method):
    matrix = np.array([[1.0, 0.0], [0.0, 1.0]])
    with pytest.raises(ValueError, match="requires metric 'euclidean'"):
        data_prep.cluster_rows(matrix, ["a", "b"], method=method, metric="cosine")


def test_cluster_rows_rejects_non_finite_distances():
    # All-zero row produces NaN cosine distance
    matrix = np.array([[0.0, 0.0], [1.0, 0.5], [0.2, 0.8]])
    with pytest.raises(ValueError, match="Non-finite pairwise distances"):
        data_prep.cluster_rows(matrix, ["zero", "a", "b"], method="average", metric="cosine")


def test_cluster_rows_single_sample_noop():
    matrix = np.array([[0.5, 0.2]])
    reordered, names, linkage_matrix = data_prep.cluster_rows(matrix, ["only"])
    assert np.array_equal(reordered, matrix)
    assert names == ["only"]
    assert linkage_matrix is None
