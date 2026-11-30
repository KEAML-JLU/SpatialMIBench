"""Parameter-free z-score / dimension-balanced concatenation."""
import numpy as np
from sklearn.preprocessing import StandardScaler


def balanced_concatenate(embeddings, *, weights=None, standardize=True,
                         dimension_balance=True, chunk_size=16384):
    if not embeddings or chunk_size < 1:
        raise ValueError("Nonempty embeddings and positive chunk_size are required")
    names = list(embeddings)
    if weights is None or (isinstance(weights, str) and weights == "equal"):
        weights = {name: 1.0 / len(names) for name in names}
    if set(weights) != set(names):
        raise ValueError("Weights must specify exactly the input modalities")
    values = np.array([weights[n] for n in names], dtype=float)
    if not np.isfinite(values).all() or np.any(values < 0) or not np.isclose(values.sum(), 1):
        raise ValueError("Modality weights must be finite, nonnegative and sum to one")
    n = next(iter(embeddings.values())).shape[0]
    for name, value in embeddings.items():
        if value.ndim != 2 or value.shape[0] != n or value.shape[1] < 1 or n < 2:
            raise ValueError(f"Invalid embedding shape for {name}: {value.shape}")
    result = np.empty((n, sum(x.shape[1] for x in embeddings.values())), dtype=np.float32)
    metadata = {}
    start = 0
    for name, value in embeddings.items():
        d = value.shape[1]
        scaler = StandardScaler()
        for i in range(0, n, chunk_size):
            block = np.asarray(value[i:i + chunk_size], dtype=np.float64)
            if not np.isfinite(block).all():
                raise ValueError(f"{name}: embedding contains NaN or Inf")
            scaler.partial_fit(block)
        factor = np.sqrt(weights[name] / (d if dimension_balance else 1))
        for i in range(0, n, chunk_size):
            block = np.asarray(value[i:i + chunk_size], dtype=np.float64)
            if standardize:
                block = scaler.transform(block)
            result[i:i + len(block), start:start + d] = block * factor
        metadata[name] = {"dimension": d, "weight": float(weights[name]), "scale": float(factor),
                          "mean": scaler.mean_.tolist(), "std": np.sqrt(scaler.var_).tolist(),
                          "constant_dimensions": int(np.count_nonzero(scaler.var_ == 0))}
        start += d
    if not np.isfinite(result).all():
        raise ValueError("Fusion overflowed float32")
    return result, metadata
