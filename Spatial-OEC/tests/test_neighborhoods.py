from importlib.util import find_spec
import unittest

if find_spec("spatial_oec") is None:
    raise unittest.SkipTest("Install the separate Spatial-OEC package to test neighborhoods.")

import anndata as ad
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

from spatial_oec.neighborhoods import aggregate_neighbors, remove_long_links


class NeighborhoodTests(unittest.TestCase):
    def test_pruning_keeps_tied_edges_and_updates_both_matrices(self):
        distances = csr_matrix([[0, 1, 1], [1, 0, 3], [1, 3, 0]], dtype=float)
        adata = ad.AnnData(obsp={"spatial_distances": distances,
                                 "spatial_connectivities": distances.sign()}, shape=(3, 0))
        adata.uns["spatial_neighbors"] = {"params": {}}
        remove_long_links(adata, distance_percentile=50)
        expected = [[0, 1, 1], [1, 0, 0], [1, 0, 0]]
        for matrix in adata.obsp.values():
            np.testing.assert_array_equal(matrix.toarray(), expected)
            self.assertEqual(matrix.nnz, 4)
        self.assertEqual(adata.uns["spatial_neighbors"]["params"]["radius"], 1)

    def test_exact_hops_with_interleaved_sections_and_an_isolated_spot(self):
        obs = pd.DataFrame({"section": ["a", "b", "a", "b", "a", "b"]}, index=list("abcdef"))
        features = np.array([1, 10, 2, 20, 4, 40], dtype=np.float32)[:, None]
        adjacency = np.eye(len(obs))
        for i, j in [(0, 2), (2, 4), (1, 3), (0, 1)]:
            adjacency[i, j] = adjacency[j, i] = 1
        adata = ad.AnnData(obs=obs, obsm={"features": features},
                           obsp={"spatial_connectivities": csr_matrix(adjacency)})
        aggregate_neighbors(adata, n_layers=3, use_rep="features", sample_key="section")
        expected = [[1, 2, 4, 0], [10, 20, 0, 0], [2, 2.5, 0, 0],
                    [20, 10, 0, 0], [4, 2, 1, 0], [40, 0, 0, 0]]
        result = adata.obsm["X_cellcharter"]
        self.assertEqual(result.dtype, np.float32)
        np.testing.assert_array_equal(result, expected)
