"""Optional centered, non-whitened PCA of the final weighted representation."""
import numpy as np
from sklearn.decomposition import PCA


def validate_pca_dimension(n_components, shape):
    if (isinstance(n_components, (bool, np.bool_))
            or not isinstance(n_components, (int, np.integer))
            or not 0 < n_components < min(shape)):
        raise ValueError("post_pca_dim must be a positive integer smaller than both n_cells and embedding dimension")


def compress_embedding(embedding, n_components):
    """Fit CPU full-SVD PCA without modifying the input; return float32 and PCA."""
    if (embedding.ndim != 2 or not np.isrealobj(embedding)
            or not np.issubdtype(embedding.dtype, np.number)
            or not np.isfinite(embedding).all()):
        raise ValueError("Post-aggregation PCA requires a finite real 2D embedding")
    validate_pca_dimension(n_components, embedding.shape)
    if not np.any(np.ptp(embedding, axis=0) > 0):
        raise ValueError("Post-aggregation PCA requires nonzero total variance")
    model = PCA(n_components=int(n_components), svd_solver="full", whiten=False)
    transformed = model.fit_transform(embedding).astype(np.float32)
    if not np.isfinite(transformed).all() or not np.isfinite(model.explained_variance_ratio_).all():
        raise ValueError("Non-finite post-aggregation PCA result")
    return transformed, model
