"""Harrell's C exactly as the competition defines it, in plain numpy."""
import numpy as np


def c_index(time, event, risk):
    """Higher risk should mean a shorter time. Same-day event vs censored counts as event first."""
    t = np.asarray(time, float)
    e = np.asarray(event).astype(bool)
    r = np.asarray(risk, float)
    ti, ri = t[e][:, None], r[e][:, None]
    pairs = (ti < t[None, :]) | ((ti == t[None, :]) & ~e[None, :])
    total = pairs.sum()
    if total == 0:
        raise ValueError("no permissible pairs")
    return float((((ri > r[None, :]) + 0.5 * (ri == r[None, :])) * pairs).sum() / total)


def stratified_score(time, event, risk, study):
    """Plain average of the C-index inside each study, which is the leaderboard score."""
    t, e, r, s = map(np.asarray, (time, event, risk, study))
    return float(np.mean([c_index(t[s == k], e[s == k], r[s == k]) for k in np.unique(s)]))
