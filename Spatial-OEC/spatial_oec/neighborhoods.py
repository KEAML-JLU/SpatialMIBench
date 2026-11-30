"""Graph routines adapted from CellCharter 0.3.7 (doi:10.1038/s41588-023-01588-4).

https://github.com/CSOgroup/cellcharter/tree/v0.3.7/src/cellcharter/gr
BSD-3-Clause (see licenses/CellCharter.txt).
"""

import numpy as np
from scipy import sparse


def remove_long_links(adata, distance_percentile=99.0):
    """Prune links above the pooled nonzero distance percentile in place."""
    conns = adata.obsp["spatial_connectivities"]
    dists = adata.obsp["spatial_distances"]
    threshold = np.percentile(np.array(dists[dists != 0]).squeeze(), distance_percentile)
    conns[dists > threshold] = 0
    dists[dists > threshold] = 0
    conns.eliminate_zeros()
    dists.eliminate_zeros()
    adata.uns["spatial_neighbors"]["params"]["radius"] = threshold


def _setdiag(array, value):
    if isinstance(array, sparse.csr_matrix):
        array = array.tolil()
    array.setdiag(value)
    array = array.tocsr()
    if value == 0:
        array.eliminate_zeros()
    return array


def _hop(adj_hop, adj, adj_visited):
    adj_hop = adj_hop @ adj
    adj_hop = adj_hop > adj_visited
    adj_visited = adj_visited + adj_hop
    return adj_hop, adj_visited


def _normalize(adj):
    deg = np.asarray(adj.sum(axis=1)).ravel()
    with np.errstate(divide="ignore"):
        deg_inv = 1 / deg
    deg_inv[deg_inv == float("inf")] = 0
    return sparse.spdiags(deg_inv, 0, len(deg), len(deg)) * adj


def _aggregate_neighbors(adj, features, n_layers):
    adj = _setdiag(adj.astype(bool), 0)
    adj_hop = adj.copy()
    adj_visited = _setdiag(adj.copy(), 1)
    blocks = [features]
    for layer in range(1, n_layers + 1):
        if layer > 1:
            adj_hop, adj_visited = _hop(adj_hop, adj, adj_visited)
        blocks.append(_normalize(adj_hop) @ features)
    return np.hstack(blocks)


def aggregate_neighbors(adata, *, n_layers, use_rep, sample_key=None):
    """Concatenate each observation's features and its exact-hop means in row order."""
    features = adata.obsm[use_rep]
    aggregated = np.empty((adata.n_obs, features.shape[1] * (n_layers + 1)), dtype=np.float32)
    if sample_key is None:
        groups = [slice(None)]
    else:
        groups = adata.obs.groupby(sample_key, sort=False, observed=True).indices.values()
    for rows in groups:
        adj = adata[rows].obsp["spatial_connectivities"]
        aggregated[rows] = _aggregate_neighbors(adj, features[rows], n_layers)
    adata.obsm["X_cellcharter"] = aggregated
