"""Family-level variability metrics. All input scores increase with variability."""

import numpy as np
from scipy.stats import rankdata


def fit_threshold(labels, scores):
    """Maximise sensitivity + specificity on pooled, shared development columns.

    At ties choose the highest cutoff. All equal scores enter as one group.
    """
    y, x = np.asarray(labels, dtype=bool), np.asarray(scores, dtype=float)
    if len(y) != len(x) or not np.all(np.isfinite(x)) or not (y.any() and (~y).any()):
        raise ValueError("Threshold fitting needs finite scores and both classes.")
    order = np.argsort(-x, kind="stable")
    x, y = x[order], y[order]
    ends = np.r_[np.flatnonzero(x[:-1] != x[1:]), len(x) - 1]
    tp = np.cumsum(y, dtype=np.int64)[ends]
    fp = 1 + ends - tp
    # Integer numerator of Youden's J avoids floating-point tie breaking.
    objective = np.r_[0, tp * (~y).sum() - fp * y.sum()]
    candidates = np.r_[np.nextafter(x[0], np.inf), x[ends]]
    return float(candidates[np.argmax(objective)])


def ratio(count, total):
    return count / total if total else np.nan


def spearman(scores, rates):
    if len(scores) < 2 or np.ptp(scores) == 0 or np.ptp(rates) == 0:
        return np.nan
    return float(np.corrcoef(rankdata(scores), rankdata(rates))[0, 1])


def evaluate(variable, rates, scores, common, cutoff):
    scored = np.isfinite(scores)
    y, x = variable[common], scores[common]
    predicted = x >= cutoff
    return dict(
        all_sites=len(scores), common_sites=int(common.sum()), scored_sites=int(scored.sum()),
        coverage=scored.mean(), common_coverage=common.mean(),
        sensitivity=ratio(np.count_nonzero(y & predicted), y.sum()),
        specificity=ratio(np.count_nonzero(~y & ~predicted), (~y).sum()),
        spearman=spearman(x, rates[common]),
        # Abstention is a failure to detect a positive, never an imputed score.
        all_positive_recall=ratio(np.count_nonzero(variable & scored & (scores >= cutoff)), variable.sum()),
    )
