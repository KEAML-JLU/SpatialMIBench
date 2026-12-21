"""Evaluate a predicted spatial partition against annotations, coordinates, embeddings and RNA expression."""
import numpy as np
import pandas as pd

from .labels import AGREEMENT, _agreement_table, _incomplete, _reference_labels, _score_table, _series
from .markers import marker_scores
from .partitions import GEOMETRY, SPATIAL, partition_scores

MARKERS = ("MarkerMoran", "MarkerGeary")
RAW_METRICS = (*AGREEMENT, *SPATIAL, *MARKERS, *GEOMETRY)
_LOWER = {"PAS", "MarkerGeary", "DB"}


def evaluate(predicted, *, reference=None, embedding=None, coordinates=None, groups=None,
             expression=None, expression_state=None, missing_reference=(), metrics=None, detailed=False):
    """Evaluate an indexed prediction Series and return one row per requested score.

    The metric index and value, direction and status columns form the CSV.
    Counts and explanations are in scores.attrs under n_observations,
    n_annotated and details. Use detailed=True for the original columns.

    reference is a Series of any reference labels. embedding and coordinates are
    indexed DataFrames. coordinates has two physical columns (x, y). groups is
    an optional section-ID Series. expression is full filtered RNA AnnData and
    expression_state is 'counts' or 'log1p_normalized'. All supplied inputs must
    have the same unique observation IDs. Rows are aligned by ID before scoring.
    """
    if not isinstance(predicted, pd.Series):
        raise ValueError("predicted must be a Series indexed by observation ID.")
    pred = _series(predicted)
    ids = pred.index
    names = RAW_METRICS if metrics is None else tuple(metrics)
    if not names or len(names) != len(set(names)) or set(names) - set(RAW_METRICS):
        raise ValueError(f"Choose distinct metrics from {RAW_METRICS}.")
    for label, obj in (("reference", reference), ("groups", groups), ("coordinates", coordinates),
                       ("embedding", embedding), ("expression", expression)):
        if obj is None:
            continue
        if label in ("reference", "groups") and not isinstance(obj, pd.Series):
            raise ValueError(f"{label} must be an indexed Series.")
        if label in ("embedding", "coordinates") and not isinstance(obj, pd.DataFrame):
            raise ValueError(f"{label} must be an indexed DataFrame.")
        index = obj.obs_names if label == "expression" else obj.index
        if not index.is_unique or len(index) != len(ids) or not ids.isin(index).all():
            raise ValueError(f"{label} observation IDs must match the predictions exactly.")
    if expression is not None and expression_state not in {"counts", "log1p_normalized"}:
        raise ValueError("Specify expression_state as counts or log1p_normalized.")

    # Eligibility is shared across all runs on this partition.
    ref = _reference_labels(reference, ids, missing_reference) if reference is not None else None
    table = pd.DataFrame(index=pd.Index(names, name="metric"))
    table["value"] = np.nan
    table["status"] = "not_applicable"
    table["detail"] = ""
    table["direction"] = ["lower" if name in _LOWER else "higher" for name in names]
    table["n_observations"] = len(ids)
    table["n_annotated"] = int(ref.notna().sum()) if ref is not None else 0
    if _incomplete(pred).any():
        table["status"] = "incomplete_prediction"
        table["detail"] = "Missing predicted labels."
        return _score_table(table, detailed)

    selected = [name for name in names if name in AGREEMENT]
    if selected:
        columns = ["value", "status", "detail"]
        table.loc[selected, columns] = _agreement_table(pred, ref, selected)[columns]

    def record(name, value, reason):
        if value is not None and np.isfinite(value):
            table.loc[name, ["value", "status"]] = [float(value), "ok"]
        else:
            table.loc[name, ["status", "detail"]] = ["undefined", reason]

    partition = []
    for family, data, required in ((GEOMETRY, embedding, "embedding"), (SPATIAL, coordinates, "coordinates")):
        selected = [name for name in names if name in family]
        if data is not None:
            partition.extend(selected)
        else:
            table.loc[selected, "detail"] = f"Requires {required}."
    if partition:
        values = partition_scores(pred, embedding=embedding, coordinates=coordinates,
                                  groups=groups, metrics_to_score=partition)
        for name, value in values.items():
            record(name, value, "Insufficient clusters or neighbors on this cohort.")

    selected = [name for name in names if name in MARKERS]
    if selected:
        if coordinates is None or expression is None:
            table.loc[selected, "detail"] = "Requires physical coordinates and full filtered RNA expression."
        else:
            values, _, _, diagnostics = marker_scores(expression, pred, coordinates, groups=groups,
                                                       expression_state=expression_state)
            for name in selected:
                record(name, values[name], diagnostics[name]["undefined_reason"])
    return _score_table(table, detailed)
