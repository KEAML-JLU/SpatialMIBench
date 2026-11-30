"""SDMBench-style top-marker union, scored on the fixed full RNA reference.

Small domains are excluded from DE only. No effect or coverage cutoff is used.
"""
from dataclasses import asdict, dataclass
import numpy as np
import pandas as pd


@dataclass(frozen=True)
class MarkerPolicy:
    top_n: int = 5
    min_cells: int = 4
    method: str = "t-test"


def select_markers(adata, labels, policy=MarkerPolicy()):
    import scanpy as sc
    labels = np.asarray(labels).astype(str)
    counts = pd.Series(labels).value_counts(sort=False).sort_index()
    eligible = counts[counts >= policy.min_cells].index.tolist()
    summary = pd.DataFrame({"group": counts.index, "n_spots": counts.values})
    summary["eligible_target"] = summary.group.isin(eligible)
    summary["n_markers"] = 0
    empty = pd.DataFrame(columns=["group", "names", "scores", "logfoldchanges", "pvals_adj"])
    diagnostics = {"policy": asdict(policy), "n_clusters_total": len(counts),
                   "n_eligible_targets": len(eligible)}
    if len(eligible) < 2:
        diagnostics["selection_status"] = f"At least two predicted clusters must each have {policy.min_cells} or more observations."
        return empty, summary, diagnostics
    mask = np.isin(labels, eligible)
    a = adata[mask].copy()
    a.obs["_pred"] = pd.Categorical(labels[mask])
    sc.tl.rank_genes_groups(a, groupby="_pred", reference="rest",
                           method=policy.method, n_genes=a.n_vars, use_raw=False,
                           corr_method="benjamini-hochberg", rankby_abs=False)
    table = sc.get.rank_genes_groups_df(a, group=None).dropna(subset=["group", "names"])
    table["group"] = table.group.astype(str)
    # Stable tie-breaking; no positive-score, effect-size or significance filter.
    selected = table.sort_values(["group", "scores", "names"], ascending=[True, False, True])
    selected = selected.groupby("group", observed=True, sort=True).head(policy.top_n).copy()
    summary["n_markers"] = summary.group.map(selected.groupby("group", observed=True).size()).fillna(0).astype(int)
    diagnostics["selection_status"] = "ok"
    return selected, summary, diagnostics


def score_markers(adata, labels, gene_scores, policy=MarkerPolicy()):
    selected, summary, diagnostics = select_markers(adata, labels, policy)
    selected = selected.merge(gene_scores, on="names", how="left", validate="many_to_one")
    union = selected.drop_duplicates("names")
    values = {}
    for score, name in (("moranI", "MarkerMoran"), ("gearyC", "MarkerGeary")):
        valid = selected[np.isfinite(selected[score])]
        counts = valid.groupby("group", observed=True).size()
        summary[score + "_n_markers"] = summary.group.map(counts).fillna(0).astype(int)
        # Per-domain medians remain diagnostics, not the final estimator.
        summary[score] = summary.group.map(valid.groupby("group", observed=True)[score].median())
        covered = summary[score + "_n_markers"] >= 1
        finite_union = union.loc[np.isfinite(union[score]), score]
        values[name] = float(finite_union.median()) if len(finite_union) else None
        reason = (diagnostics["selection_status"] if diagnostics["n_eligible_targets"] < 2
                  else "No selected marker gene has a finite spatial score.")
        diagnostics[name] = {
            "cluster_coverage": float(covered.mean()) if len(summary) else 0.,
            "spot_coverage": float(summary.loc[covered, "n_spots"].sum() / len(labels)) if len(labels) else 0.,
            "n_covered_clusters": int(covered.sum()), "n_marker_rows": len(valid),
            "n_valid_unique_genes": len(finite_union),
            "undefined_reason": reason if not len(finite_union) else ""}
    selected["spatial_status"] = np.where(np.isfinite(selected.moranI) & np.isfinite(selected.gearyC), "ok", "constant_or_nonfinite_gene")
    diagnostics["n_unique_selected_genes"] = int(union.names.nunique())
    return values, selected, summary, diagnostics


def marker_scores(expression, predicted, coordinates, *, groups=None, expression_state="log1p_normalized"):
    """Score full filtered RNA log1p expression, a partition and physical x,y.

    expression is AnnData normalized to 10,000 counts per observation before
    log1p (or a specified log-normalized reference). Keep all filtered genes.
    """
    from scipy import sparse
    from .labels import _align, _incomplete
    from .partitions import _matrix, _groups
    from .spatial import autocorrelation, graph

    ids = expression.obs_names
    if not ids.is_unique or ids.hasnans or not expression.var_names.is_unique:
        raise ValueError("Expression observation and gene IDs must be unique.")
    labels = _align(predicted, ids)
    if _incomplete(labels).any() or not len(labels):
        raise ValueError("Provide a complete predicted partition.")
    xy = _matrix(coordinates, ids, "coordinates")
    if xy.shape[1] != 2:
        raise ValueError("Supply two physical coordinate columns.")
    import anndata as ad
    if expression.X is None or not expression.n_vars:
        raise ValueError("Marker scores require a nonempty full filtered RNA matrix in X.")
    if np.issubdtype(expression.X.dtype, np.complexfloating):
        raise ValueError("RNA expression must be real-valued.")
    x = expression.X.astype(np.float64)
    values = x.data if sparse.issparse(x) else x
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("Supply finite, nonnegative full filtered RNA expression.")
    if expression_state == "counts":
        if not np.allclose(values, np.round(values), atol=1e-8, rtol=0):
            raise ValueError("RNA declared as counts must be integer-valued.")
        totals = np.asarray(x.sum(axis=1)).ravel()
        factors = np.divide(1e4, totals, out=np.zeros_like(totals), where=totals > 0)
        if sparse.issparse(x):
            x = (sparse.diags(factors) @ x).tocsr()
            x.data = np.log1p(x.data)
        else:
            x = np.log1p(x * factors[:, None])
    elif expression_state != "log1p_normalized":
        raise ValueError("Declare expression_state as counts or log1p_normalized.")
    expression = ad.AnnData(x, obs=pd.DataFrame(index=ids), var=pd.DataFrame(index=expression.var_names))
    expression.uns["log1p"] = {"base": None}
    w = graph(xy, ids.to_numpy(), _groups(groups, ids), k=6, row_normalize=True)
    moran, geary = autocorrelation(expression.X, w)
    genes = pd.DataFrame({"names": expression.var_names, "moranI": moran, "gearyC": geary})
    return score_markers(expression, labels, genes)
