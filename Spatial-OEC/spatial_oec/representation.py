"""Fixed, non-learned weighting of intrinsic and exact-hop feature blocks."""
import numpy as np


def weight_spatial_blocks(embedding, *, n_layers, spatial_weight=None):
    """Return H unchanged by default; otherwise weight self vs all hop blocks.

    For L > 0, coefficients are sqrt(1-lambda) for self and
    sqrt(lambda/L) for each hop. These are coefficients, not variance fractions.
    With L=0 only None or 0 is meaningful. No input array is modified.
    """
    if not isinstance(n_layers, int) or n_layers < 0:
        raise ValueError("n_layers must be a nonnegative integer")
    if embedding.ndim != 2 or embedding.shape[1] % (n_layers + 1):
        raise ValueError("Embedding must contain equally sized self/hop blocks")
    if spatial_weight is None:
        return embedding
    if not np.isfinite(spatial_weight) or not 0 <= spatial_weight <= 1:
        raise ValueError("spatial_weight must be finite and in [0, 1]")
    if n_layers == 0:
        if spatial_weight != 0:
            raise ValueError("Nonzero spatial_weight requires n_layers > 0")
        return embedding
    result = embedding.copy()
    width = result.shape[1] // (n_layers + 1)
    result[:, :width] *= np.sqrt(1 - spatial_weight)
    result[:, width:] *= np.sqrt(spatial_weight / n_layers)
    return result
