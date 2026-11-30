"""Build a sample-aware graph and aggregate features over exact-hop neighborhoods."""
import numpy as np
import pandas as pd
from scipy.sparse.csgraph import connected_components


def spatial_aggregate(adata, *, graph="delaunay", n_neighbors=6, n_layers=1,
                      distance_percentile=99.0, sample_key=None):
    if not isinstance(n_layers, int) or n_layers < 0:
        raise ValueError("n_layers must be a nonnegative integer")
    if n_layers == 0:
        # No graph, pruning, geometry checks or neighborhood computation.
        adata.obsm["X_cellcharter"] = adata.obsm["X_multimodal_concat"]
        return {"enabled": False, "type": None, "sample_key": sample_key}, {
            "graph_sec": 0.0, "aggregation_sec": 0.0,
        }

    from .neighborhoods import aggregate_neighbors, remove_long_links
    import squidpy as sq
    from time import perf_counter

    if graph not in {"delaunay", "knn"}:
        raise ValueError("graph must be delaunay or knn")
    if distance_percentile is not None and not 0 < distance_percentile <= 100:
        raise ValueError("distance_percentile must be in (0, 100] or None")
    if sample_key:
        adata.obs[sample_key] = pd.Categorical(adata.obs[sample_key])
        groups = adata.obs.groupby(sample_key, observed=True).indices.values()
    else:
        groups = [np.arange(adata.n_obs)]
    for indices in groups:
        coords = adata.obsm["spatial"][indices]
        if len(np.unique(coords, axis=0)) != len(coords):
            raise ValueError("Duplicate coordinates within a sample; resolve them before graph construction")
        if graph == "delaunay" and (len(coords) < 3 or np.linalg.matrix_rank(coords - coords.mean(0)) < 2):
            raise ValueError("Delaunay requires at least three noncollinear cells per sample")
        if graph == "knn" and not 0 < n_neighbors < len(coords):
            raise ValueError("n_neighbors must be smaller than every sample size")
    t = perf_counter()
    if not hasattr(sq.gr, "spatial_neighbors_delaunay"):
        # Squidpy 1.6 exposes both builders through spatial_neighbors.
        sq.gr.spatial_neighbors(adata, spatial_key="spatial", library_key=sample_key,
                                coord_type="generic", delaunay=(graph == "delaunay"), n_neighs=n_neighbors)
    elif graph == "delaunay":
        sq.gr.spatial_neighbors_delaunay(
            adata, spatial_key="spatial", library_key=sample_key)
    else:
        sq.gr.spatial_neighbors_knn(
            adata, spatial_key="spatial", n_neighs=n_neighbors,
            library_key=sample_key)
    edges_before = int(adata.obsp["spatial_connectivities"].nnz)
    if distance_percentile is not None:
        remove_long_links(adata, distance_percentile=distance_percentile)
    adjacency = adata.obsp["spatial_connectivities"]
    graph_info = {"enabled": True, "type": graph, "distance_percentile": distance_percentile,
                  "sample_key": sample_key, "edges_before_pruning": edges_before,
                  "edges_after_pruning": int(adjacency.nnz),
                  "isolated_cells": int(np.count_nonzero(adjacency.getnnz(axis=1) == 0)),
                  "connected_components": int(connected_components(adjacency, return_labels=False)),
                  "long_edge_threshold": adata.uns["spatial_neighbors"]["params"].get("radius")}
    graph_time = perf_counter() - t
    t = perf_counter()
    aggregate_neighbors(adata, n_layers=n_layers, use_rep="X_multimodal_concat", sample_key=sample_key)
    return graph_info, {"graph_sec": graph_time, "aggregation_sec": perf_counter() - t}
