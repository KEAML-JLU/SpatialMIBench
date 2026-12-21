from collections.abc import Mapping
from dataclasses import dataclass
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter
import json

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from . import __version__
from .clustering import fit_kmeans
from .inputs import align_modalities
from .fusion import balanced_concatenate
from .spatial import spatial_aggregate


def _json_default(value):
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, Path):
        return str(value)
    raise TypeError(f"Cannot serialize {type(value)}")


@dataclass
class SpatialOECResult:
    adata: ad.AnnData
    modality_embeddings: dict
    metadata: dict
    runtime: dict
    model: object
    post_pca_model: object = None

    @property
    def embedding(self):
        return self.adata.obsm["X_cellcharter"]

    @property
    def labels(self):
        """Return fitted cluster labels, or None for an embedding-only run."""
        if self.model is None:
            return None
        return np.asarray(self.adata.obs["spatial_oec_cluster"].astype(str))

    def save(self, directory):
        """Write this run's artifacts, replacing earlier Spatial-OEC results in the directory."""
        directory = Path(directory)
        directory.mkdir(parents=True, exist_ok=True)
        metadata_file = directory / "metadata.json"
        previous = {}
        if metadata_file.is_file():
            try:
                previous = json.loads(metadata_file.read_text(encoding="utf-8"))
            except ValueError:
                pass
        obsolete = set()
        if (isinstance(previous, dict) and previous.get("method") == "Spatial-OEC"
                and isinstance(previous.get("modalities"), list)):
            obsolete.update({"metadata.json", "runtime.json", "metrics.json", "failure.json",
                             "embedding_multimodal_concat.npy", "embedding_cellcharter.npy"})
            for field, filename in (("clustering", "clusters.csv"), ("post_pca", "post_pca.npz"),
                                    ("graph", "spatial_connectivities.npz")):
                if previous.get(field, {}).get("enabled"):
                    obsolete.add(filename)
            obsolete.update(f"embedding_modality_{name}.npy" for name in previous["modalities"]
                            if isinstance(name, str) and name.replace("_", "").isalnum())
        with TemporaryDirectory(dir=directory) as temporary:
            staging = Path(temporary)
            self._write_artifacts(staging)
            artifacts = list(staging.iterdir())
            for artifact in artifacts:
                target = directory / artifact.name
                if target.is_dir() or (artifact.name not in obsolete and (target.exists() or target.is_symlink())):
                    raise FileExistsError(f"Cannot replace {target}. Choose a new output directory.")
            for artifact in artifacts:
                artifact.replace(directory / artifact.name)
                obsolete.discard(artifact.name)
            for name in obsolete:
                path = directory / name
                if path.is_file() or path.is_symlink():
                    path.unlink()

    def _write_artifacts(self, directory):
        for name, value in self.modality_embeddings.items():
            if not isinstance(name, str) or not name.replace("_", "").isalnum():
                raise ValueError("Modality names must be alphanumeric or underscores for artifact saving")
            np.save(directory / f"embedding_modality_{name}.npy", value)
        np.save(directory / "embedding_multimodal_concat.npy", self.adata.obsm["X_multimodal_concat"])
        np.save(directory / "embedding_cellcharter.npy", self.embedding)
        if self.post_pca_model is not None:
            pca = self.post_pca_model
            np.savez_compressed(directory / "post_pca.npz", mean=pca.mean_,
                components=pca.components_, explained_variance=pca.explained_variance_,
                explained_variance_ratio=pca.explained_variance_ratio_,
                singular_values=pca.singular_values_)
        clusters_path = directory / "clusters.csv"
        if self.model is not None:
            pd.DataFrame({"cell_id": self.adata.obs_names, "spatial_oec_cluster": self.labels}).to_csv(
                clusters_path, index=False)
        if "spatial_connectivities" in self.adata.obsp:
            sparse.save_npz(directory / "spatial_connectivities.npz", self.adata.obsp["spatial_connectivities"])
        for name, value in (("metadata", self.metadata), ("runtime", self.runtime),
                            ("metrics", self.metadata["clustering"])):
            (directory / f"{name}.json").write_text(
                json.dumps(value, indent=2, default=_json_default, allow_nan=False), encoding="utf-8")


def run_spatial_oec(modalities, *, n_clusters=None, spatial_key="spatial", representation_keys=None,
               dimensions=32, sample_key="auto", weights="equal", standardize=True,
               dimension_balance=True, graph="delaunay", n_neighbors=6, n_layers=1,
               distance_percentile=99.0, seed=0, device="cpu", spatial_weight="auto", post_pca_dim=None):
    """Integrate precomputed modality embeddings and return the spatial representation.

    ``post_pca_dim=None`` preserves the representation; an explicit integer adds
    centered full-SVD PCA (no whitening) after weighting and before optional k-means clustering.
    ``dimensions`` selects leading components: default 32 for every modality,
    a mapping for per-modality limits, or explicit None to retain all.
    Set ``n_clusters`` to fit k-means on all rows of the final embedding.
    The default ``None`` returns an embedding without cluster labels.
    Default ``spatial_weight="auto"`` resolves to 0.5 for positive layers and
    0 for L=0. Explicit None preserves unweighted self/hop blocks. Otherwise a
    fixed weight in [0, 1] controls intrinsic versus neighborhood coefficients.
    """
    started = perf_counter()
    if isinstance(spatial_weight, str) and spatial_weight == "auto":
        spatial_weight = 0.0 if n_layers == 0 else 0.5
    if spatial_weight is not None:
        if not np.isfinite(spatial_weight) or not 0 <= spatial_weight <= 1:
            raise ValueError("spatial_weight must be finite and in [0, 1]")
        if n_layers == 0 and spatial_weight != 0:
            raise ValueError("Nonzero spatial_weight requires n_layers > 0")
    if not modalities:
        raise ValueError("At least two modalities are required")
    if sample_key == "auto":
        first = next(iter(modalities.values()))
        sample_key = next((k for k in ("section_id", "sample_id", "slide_ID") if k in first.obs), None)
    if n_clusters is not None and (not isinstance(n_clusters, (int, np.integer)) or not 1 <= n_clusters <= len(next(iter(modalities.values())))):
        raise ValueError("n_clusters must be a positive integer no larger than n_cells")
    if device != "cpu":
        raise ValueError("Spatial-OEC runs on CPU.")
    modalities = align_modalities(modalities, spatial_key=spatial_key, sample_key=sample_key)
    if representation_keys is not None and not isinstance(representation_keys, Mapping):
        raise ValueError("representation_keys must map modality names to embedding keys")
    for setting, mapping in (("representation_keys", representation_keys), ("dimensions", dimensions)):
        if isinstance(mapping, Mapping) and (unknown := mapping.keys() - modalities.keys()):
            raise ValueError(f"Unknown modalities in {setting}: {sorted(unknown)}")
    first = next(iter(modalities.values()))
    representations, sources = {}, {}
    for name, data in modalities.items():
        key = (representation_keys or {}).get(name, "X_pca")
        if key not in data.obsm:
            raise ValueError(f"{name}: missing embedding {key}")
        value = data.obsm[key]
        if sparse.issparse(value):
            raise ValueError(f"{name}: expected dense low-dimensional embedding")
        value = np.asarray(value)
        if value.ndim != 2 or value.shape[1] == 0 or not np.isrealobj(value) or not np.issubdtype(value.dtype, np.number):
            raise ValueError(f"{name}: embedding must be a real numeric nonempty 2D matrix")
        dim = dimensions.get(name) if isinstance(dimensions, Mapping) else dimensions
        if dim is not None and (isinstance(dim, bool) or not isinstance(dim, (int, np.integer)) or dim < 1):
            raise ValueError(f"{name}: dimensions must be positive integers")
        representations[name] = value[:, :dim] if dim is not None else value
        sources[name] = {"representation_key": key, "available_dimension": value.shape[1],
                         "used_dimension": representations[name].shape[1]}
    extraction_sec = perf_counter() - started
    if post_pca_dim is not None:
        from .compression import validate_pca_dimension
        validate_pca_dimension(post_pca_dim,
            (len(first), sum(x.shape[1] for x in representations.values()) * (n_layers + 1)))
    t = perf_counter()
    concat, balance_info = balanced_concatenate(representations, weights=weights,
                            standardize=standardize, dimension_balance=dimension_balance)
    fusion_sec = perf_counter() - t
    obs = pd.DataFrame(index=first.obs_names.copy())
    if sample_key:
        obs[sample_key] = first.obs[sample_key].copy()
    work = ad.AnnData(X=sparse.csr_matrix((len(first), 0), dtype=np.float32), obs=obs)
    work.obsm["spatial"] = np.asarray(first.obsm[spatial_key])
    work.obsm["X_multimodal_concat"] = concat
    graph_info, spatial_runtime = spatial_aggregate(work, graph=graph, n_neighbors=n_neighbors,
        n_layers=n_layers, distance_percentile=distance_percentile, sample_key=sample_key)
    from .representation import weight_spatial_blocks
    t = perf_counter()
    work.obsm["X_cellcharter"] = weight_spatial_blocks(
        work.obsm["X_cellcharter"], n_layers=n_layers, spatial_weight=spatial_weight)
    spatial_runtime["block_weighting_sec"] = perf_counter() - t
    expected = (len(first), concat.shape[1] * (n_layers + 1))
    if work.obsm["X_cellcharter"].shape != expected or not np.isfinite(work.obsm["X_cellcharter"]).all():
        raise ValueError("Invalid spatial embedding shape or non-finite entries")
    aggregation_shape = expected
    post_pca_model = None
    pca_info = {"enabled": False}
    if post_pca_dim is not None:
        from .compression import compress_embedding
        work.obsm["X_cellcharter"], post_pca_model = compress_embedding(
            work.obsm["X_cellcharter"], post_pca_dim)
        expected = work.obsm["X_cellcharter"].shape
        pca_info = {"enabled": True, "n_components": int(post_pca_dim),
            "solver": "full", "whiten": False, "device": "cpu",
            "sklearn_version": version("scikit-learn"),
            "input_dimension": aggregation_shape[1],
            "retained_variance_ratio": float(post_pca_model.explained_variance_ratio_.sum())}
    model = None
    clustering_sec = 0.0
    cluster_info = {"enabled": False}
    if n_clusters is not None:
        t = perf_counter()
        model, cluster_info = fit_kmeans(work.obsm["X_cellcharter"], n_clusters=n_clusters, seed=seed)
        work.obs["spatial_oec_cluster"] = pd.Categorical(model.labels_)
        clustering_sec = perf_counter() - t
    metadata = {"method": "Spatial-OEC", "version": __version__, "n_cells": len(first),
                "modalities": list(modalities), "seed": seed, "device": device,
                "representations": sources,
                "standardize": standardize, "dimension_balance": dimension_balance,
                "fusion": "concatenate", "balance": balance_info, "graph": graph_info,
                "n_layers": n_layers, "spatial_weight": spatial_weight,
                "aggregation": "mean_exact_hops" if n_layers else "none",
                "embedding_shape": list(expected), "aggregation_embedding_shape": list(aggregation_shape),
                "post_pca": pca_info, "clustering": cluster_info,
                "versions": {p: version(p) for p in ("scikit-learn", "squidpy", "anndata", "numpy")}}
    runtime = {"status": "success", "input_extraction_sec": extraction_sec,
               "fusion_sec": fusion_sec, **spatial_runtime,
               "clustering_sec": clustering_sec,
               "total_sec": perf_counter() - started}
    metadata = json.loads(json.dumps(metadata, default=_json_default, allow_nan=False))
    return SpatialOECResult(work, representations, metadata, runtime, model, post_pca_model)
