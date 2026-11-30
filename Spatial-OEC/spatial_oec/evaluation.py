"""Cluster a precomputed spatial embedding."""
from time import perf_counter

from .clustering import fit_kmeans


def cluster_embedding(embedding, *, n_clusters, method="kmeans", seed=0,
                      n_init=10, max_iter=300, device="cpu"):
    """Return k-means labels in input row order and the fitted parameters."""
    if method != "kmeans" or device != "cpu":
        raise ValueError("Spatial-OEC uses k-means on CPU.")
    started = perf_counter()
    model, info = fit_kmeans(embedding, n_clusters=n_clusters, seed=seed,
                             n_init=n_init, max_iter=max_iter)
    info["clustering_sec"] = perf_counter() - started
    return model.labels_, info
