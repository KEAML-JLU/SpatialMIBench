"""Raw geometry and spatial scores for an already predicted partition."""
import numpy as np
import pandas as pd
from scipy.sparse.csgraph import connected_components
from sklearn import config_context, metrics

from .labels import _align, _incomplete, _series
from .spatial import graph, neighbors, shared_samples


def _matrix(frame, index, name):
    if not isinstance(frame, pd.DataFrame) or not frame.index.is_unique or frame.index.hasnans:
        raise ValueError(f"{name} must be a DataFrame with unique observation IDs.")
    if len(frame) != len(index) or not index.isin(frame.index).all():
        raise ValueError(f"{name} observation IDs must match the predictions.")
    values = frame.loc[index].to_numpy()
    if np.iscomplexobj(values):
        raise ValueError(f"{name} must contain real numeric columns.")
    if values.dtype.kind not in "fiu" or name == "coordinates":
        values = values.astype(float)
    if not values.shape[1] or not np.isfinite(values).all():
        raise ValueError(f"{name} must contain finite numeric columns.")
    return values


def _groups(groups, index):
    if groups is None:
        return np.zeros(len(index), dtype=int)
    groups = _align(groups, index)
    if groups.isna().any() or groups.astype(str).str.strip().eq("").any():
        raise ValueError("Section IDs must be complete.")
    return groups.astype(str).to_numpy()


GEOMETRY = ("Silhouette", "CH", "DB")
SPATIAL = ("PAS", "ASW_spatial", "connectedness")


def partition_scores(predicted, *, embedding=None, coordinates=None, groups=None, metrics_to_score=None):
    """Score the requested geometry and spatial endpoints on one indexed cohort."""
    if not isinstance(predicted, pd.Series):
        raise ValueError("Supply predictions as an indexed Series.")
    predicted = _series(predicted)
    if _incomplete(predicted).any():
        raise ValueError("Provide a complete predicted partition.")
    index = predicted.index
    ids = index.astype(str).to_numpy()
    if len(set(ids)) != len(ids):
        raise ValueError("Observation IDs must remain unique as strings.")
    labels = predicted.astype(str).to_numpy()
    sections = _groups(groups, index)
    xy = _matrix(coordinates, index, "coordinates") if coordinates is not None else None
    if xy is not None and xy.shape[1] != 2:
        raise ValueError("Supply physical x and y.")
    z = _matrix(embedding, index, "embedding") if embedding is not None else None
    available = (GEOMETRY if z is not None else ()) + (SPATIAL if xy is not None else ())
    names = tuple(metrics_to_score) if metrics_to_score is not None else available
    if not names or set(names) - set(available):
        raise ValueError("Requested partition scores require the corresponding embedding or coordinates.")
    scores = dict.fromkeys(names, np.nan)
    k = len(set(labels))
    if k < 2:
        return pd.Series(scores, name="value").rename_axis("metric")
    if z is not None and k < len(ids):
        if "CH" in scores:
            scores["CH"] = metrics.calinski_harabasz_score(z, labels)
        if "DB" in scores:
            scores["DB"] = metrics.davies_bouldin_score(z, labels)
        if "Silhouette" in scores:
            samples = ([np.arange(len(ids))] if len(ids) <= 20000 else
                       shared_samples(ids, xy, sections, 5000, repeats=5, seed=0))
            with config_context(working_memory=256):
                values = [metrics.silhouette_score(z[ix], labels[ix]) for ix in samples
                          if 1 < len(set(labels[ix])) < len(ix)]
            if values:
                scores["Silhouette"] = np.median(values)
    if "PAS" in scores:
        nn = neighbors(xy, ids, sections, 10)
        if all(nn):
            scores["PAS"] = np.mean([np.sum(labels[row] != labels[i]) > len(row) / 2
                                     for i, row in enumerate(nn)])
    if "connectedness" in scores:
        weights = graph(xy, ids, sections, k=6)
        fractions = []
        for label in np.unique(labels):
            ix = np.flatnonzero(labels == label)
            _, components = connected_components(weights[ix][:, ix], directed=False)
            fractions.append(np.bincount(components).max() / len(ix))
        scores["connectedness"] = np.mean(fractions)
    if "ASW_spatial" in scores:
        weighted_sum = 0.0
        with config_context(working_memory=256):
            for section in np.unique(sections):
                sel = sections == section
                local = labels[sel]
                if not 1 < len(set(local)) < len(local):
                    break
                weighted_sum += len(local) * metrics.silhouette_score(xy[sel], local)
            else:
                scores["ASW_spatial"] = (weighted_sum / len(ids) + 1) / 2
    return pd.Series(scores, name="value").rename_axis("metric")
