"""K-means on the final spatial embedding."""
import numpy as np
from sklearn.cluster import KMeans


def fit_kmeans(embedding, *, n_clusters, seed=0, n_init=10, max_iter=300):
    value = np.asarray(embedding)
    if value.ndim != 2 or min(value.shape) == 0 or not np.isfinite(value).all():
        raise ValueError("embedding must be a finite nonempty 2D matrix")
    if (isinstance(n_clusters, bool) or not isinstance(n_clusters, (int, np.integer))
            or not 1 <= n_clusters <= len(value)):
        raise ValueError("n_clusters must be between 1 and the number of cells")

    model = KMeans(n_clusters=n_clusters, init="k-means++", n_init=n_init, algorithm="lloyd",
                   max_iter=max_iter, tol=1e-4, random_state=seed)
    model.fit(value)
    return model, {
        "enabled": True, "method": "kmeans", "n_clusters": int(n_clusters), "seed": int(seed),
        "init": model.init, "n_init": model.n_init, "algorithm": model.algorithm,
        "max_iter": model.max_iter, "tol": model.tol,
        "iterations": int(model.n_iter_), "inertia": float(model.inertia_),
    }
