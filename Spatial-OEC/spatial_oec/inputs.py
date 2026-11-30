"""Read observation metadata, coordinates and modality embeddings from AnnData files."""
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
from scipy import sparse


def read_shared(path, *, representation="X_pca", spatial_key="spatial"):
    # Public API in current AnnData; compatibility for older AnnData versions.
    try:
        from anndata.io import read_elem
    except ImportError:
        from anndata.experimental import read_elem
    path = Path(path)
    with h5py.File(path, "r") as handle:
        obs = read_elem(handle["obs"])
        obsm = {}
        for key in (representation, spatial_key):
            if key not in handle["obsm"]:
                raise ValueError(f"{path}: missing obsm[{key!r}]")
            obsm[key] = read_elem(handle["obsm"][key])
    return ad.AnnData(X=sparse.csr_matrix((len(obs), 0), dtype=np.float32), obs=obs, obsm=obsm)


def align_modalities(modalities, *, spatial_key="spatial", sample_key=None):
    """Align paired modalities to the observation order of the first modality."""
    if len(modalities) < 2:
        raise ValueError("Spatial-OEC requires at least two paired modalities")
    first = next(iter(modalities.values()))
    names = first.obs_names
    if len(names) < 2 or not names.is_unique or names.hasnans or any(not str(name).strip() for name in names):
        raise ValueError("Supply at least two cells with unique, nonempty identifiers")
    aligned = {}
    reference_coords = None
    for name, data in modalities.items():
        if not data.obs_names.is_unique or len(data) != len(names):
            raise ValueError(f"{name}: duplicate or missing paired cells")
        order = data.obs_names.get_indexer(names)
        if np.any(order < 0):
            raise ValueError(f"{name}: cell sets differ")
        data = data if data.obs_names.equals(names) else data[order].copy()
        if spatial_key not in data.obsm:
            raise ValueError(f"{name}: missing coordinates {spatial_key}")
        coords = np.asarray(data.obsm[spatial_key])
        if coords.shape != (len(names), 2) or coords.dtype.kind not in "fiu" or not np.isfinite(coords).all():
            raise ValueError(f"{name}: coordinates must be finite real (n_cells, 2)")
        if reference_coords is not None and not np.array_equal(coords, reference_coords):
            raise ValueError(f"{name}: coordinates disagree after cell alignment")
        reference_coords = coords
        if sample_key:
            if (sample_key not in data.obs or data.obs[sample_key].isna().any()
                    or data.obs[sample_key].astype(str).str.strip().eq("").any()):
                raise ValueError(f"{name}: missing sample identifiers {sample_key}")
            if not np.array_equal(data.obs[sample_key].astype(str), first.obs[sample_key].astype(str)):
                raise ValueError(f"{name}: sample identifiers disagree after alignment")
        aligned[name] = data
    return aligned
