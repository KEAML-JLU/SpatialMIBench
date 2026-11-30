"""Agreement between a predicted partition and an independent annotation."""
import numpy as np
import pandas as pd
from sklearn import metrics

AGREEMENT = {
    "ARI": metrics.adjusted_rand_score,
    "AMI": metrics.adjusted_mutual_info_score,
    "NMI": metrics.normalized_mutual_info_score,
}


def _series(values):
    if isinstance(values, pd.Series):
        result = values
    else:
        if isinstance(values, (str, bytes)) or np.ndim(values) != 1:
            raise ValueError("Supply a one-dimensional sequence of labels.")
        result = pd.Series(values)
    if (result.empty or result.index.hasnans or not result.index.is_unique
            or any(not str(value).strip() for value in result.index)):
        raise ValueError("Observation IDs must be nonmissing and unique in a nonempty cohort.")
    return result


def _align(values, index):
    values = _series(values)
    if len(values) != len(index) or not index.isin(values.index).all():
        raise ValueError("Observation IDs must match across the full cohort.")
    return values.reindex(index)


def _incomplete(labels):
    return labels.isna() | labels.astype("string").str.strip().str.lower().isin(["", "-1", "nan", "none"])


def _reference_labels(reference, index, missing_reference):
    ref = _align(reference, index)
    tokens = ref.astype("string").str.strip().str.casefold()
    if isinstance(missing_reference, str):
        missing_reference = (missing_reference,)
    missing = {str(value).strip().casefold() for value in missing_reference}
    return ref.mask(ref.isna() | tokens.isin(missing | {""}))


def _agreement_table(pred, ref, names):
    valid = ref.notna() if ref is not None else None
    n_annotated = int(valid.sum()) if valid is not None else 0
    if _incomplete(pred).any():
        status = "incomplete_prediction"
    elif ref is None:
        status = "not_applicable"
    else:
        status = "ok" if n_annotated else "undefined"
    scores = dict.fromkeys(names, np.nan)
    if status == "ok" and scores:
        truth, predicted = ref[valid].astype(str), pred[valid].astype(str)
        scores = {name: float(AGREEMENT[name](truth, predicted)) for name in names}
    values = pd.Series(scores, name="value", dtype=float).rename_axis("metric")
    return values.to_frame().assign(status=status, n_observations=len(pred), n_annotated=n_annotated)


def evaluate_labels(predicted, reference=None, *, missing_reference=()):
    """Return three raw scores, status and cohort sizes. Series align by observation ID.

    Two ordinary sequences use positional order. Pass two Series to align
    independently ordered inputs. Declare dataset-specific missing annotations
    such as 'unknown' in missing_reference.
    """
    pred = _series(predicted)
    if reference is not None and isinstance(predicted, pd.Series) != isinstance(reference, pd.Series):
        raise ValueError("Use two indexed Series or two positional label sequences.")
    ref = _reference_labels(reference, pred.index, missing_reference) if reference is not None else None
    return _agreement_table(pred, ref, AGREEMENT)
