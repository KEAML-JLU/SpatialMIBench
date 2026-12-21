from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

if find_spec("spatial_oec") is None:
    raise unittest.SkipTest("Install the separate Spatial-OEC package to test clustering.")

import anndata as ad
import numpy as np
import pandas as pd
from sklearn.cluster import KMeans

from spatial_oec import run_spatial_oec
from spatial_oec.evaluation import cluster_embedding


class ClusteringTests(unittest.TestCase):
    def test_precomputed_embedding_matches_sklearn_kmeans(self):
        embedding = np.random.default_rng(10).normal(size=(50, 4)).astype(np.float32)
        for seed in (0, 4):
            with self.subTest(seed=seed):
                options = {} if seed == 0 else {"seed": seed}
                labels, info = cluster_embedding(embedding, n_clusters=5, **options)
                expected = KMeans(n_clusters=5, init="k-means++", n_init=10, algorithm="lloyd",
                                  max_iter=300, tol=1e-4, random_state=seed).fit(embedding)
                np.testing.assert_array_equal(labels, expected.labels_)
                self.assertEqual(info["n_init"], 10)
                self.assertEqual(info["seed"], seed)
                self.assertEqual(info["method"], "kmeans")

    def test_clustered_and_embedding_only_outputs(self):
        rng = np.random.default_rng(12)
        obs = pd.DataFrame(index=[f"spot-{i}" for i in range(30)])
        xy = rng.random((len(obs), 2))
        modalities = {
            name: ad.AnnData(obs=obs.copy(), obsm={"spatial": xy, "X_pca": rng.normal(size=(30, 4))})
            for name in ("RNA", "Protein")
        }
        settings = {"n_layers": 0, "post_pca_dim": 2}
        with TemporaryDirectory() as directory:
            result = run_spatial_oec(modalities, n_clusters=3, **settings)
            result.save(directory)
            saved = np.load(Path(directory) / "embedding_cellcharter.npy")
            self.assertEqual(saved.shape, (len(obs), 2))
            labels, _ = cluster_embedding(saved, n_clusters=3)
            clusters_path = Path(directory) / "clusters.csv"
            table = pd.read_csv(clusters_path).set_index("cell_id")
            np.testing.assert_array_equal(table.index, obs.index)
            np.testing.assert_array_equal(table["spatial_oec_cluster"], labels)
            self.assertIsInstance(result.model, KMeans)
            self.assertEqual(result.model.n_features_in_, saved.shape[1])

            embedding_only = run_spatial_oec(modalities, **settings)
            self.assertIsNone(embedding_only.labels)
            embedding_only.runtime["invalid_value"] = object()
            with self.assertRaises(TypeError):
                embedding_only.save(directory)
            self.assertTrue(clusters_path.is_file())
            del embedding_only.runtime["invalid_value"]
            embedding_only.save(directory)
            np.testing.assert_array_equal(embedding_only.embedding, saved)
            self.assertFalse(embedding_only.metadata["clustering"]["enabled"])
            self.assertNotIn("spatial_oec_cluster", embedding_only.adata.obs)
            self.assertFalse(clusters_path.exists())

            destination = Path(directory)
            unrelated = destination / "other"
            unrelated.mkdir()
            existing = unrelated / "clusters.csv"
            existing.write_text("keep")
            embedding_only.save(unrelated)
            self.assertEqual(existing.read_text(), "keep")
            with self.assertRaises(FileExistsError):
                result.save(unrelated)
            self.assertEqual(existing.read_text(), "keep")
            conflict = destination / "conflict"
            conflict.mkdir()
            (conflict / "clusters.csv").write_text("keep")
            with self.assertRaises(FileExistsError):
                result.save(conflict)
            self.assertEqual((conflict / "clusters.csv").read_text(), "keep")
            self.assertFalse((conflict / "metadata.json").exists())

            (destination / "failure.json").write_text("{}")
            (destination / "notes.txt").write_text("keep")
            other = run_spatial_oec({"RNA": modalities["RNA"], "ADT": modalities["Protein"]}, n_layers=0)
            other.save(directory)
            self.assertEqual((destination / "notes.txt").read_text(), "keep")
            for name in ("post_pca.npz", "embedding_modality_Protein.npy", "failure.json"):
                self.assertFalse((destination / name).exists(), name)
            self.assertTrue((destination / "embedding_modality_ADT.npy").is_file())

    def test_unknown_modality_keys_are_rejected(self):
        data = ad.AnnData(np.ones((3, 2)), obsm={"spatial": np.eye(3, 2), "X_pca": np.eye(3, 2)})
        for options in ({"representation_keys": {"Protien": "X_pca"}}, {"dimensions": {"Protien": 1}}):
            with self.subTest(options=options), self.assertRaisesRegex(ValueError, "Protien"):
                run_spatial_oec({"RNA": data, "Protein": data}, n_layers=0, **options)
