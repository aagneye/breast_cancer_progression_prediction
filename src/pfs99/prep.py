"""Turns a feature frame into a clean matrix, using training statistics only."""
import numpy as np


def usable(frame, min_count):
    """Columns in which enough patients differ from the most common value."""
    out = []
    for c in frame:
        v = frame[c].dropna()
        if len(v) and len(v) - v.value_counts().iloc[0] >= min_count:
            out.append(c)
    return out


class RawColumns:
    """Usable columns as they are, gaps included, for trees that handle missing values themselves."""

    def __init__(self, min_count=10):
        self.min_count = min_count

    def fit(self, frame):
        self.columns = usable(frame, self.min_count)
        return self

    def transform(self, frame):
        return frame.reindex(columns=self.columns).to_numpy(float)


class Prep:
    def __init__(self, min_count=15, clip=4.0, flags=False, min_gap=0.05, trim=None):
        self.min_count, self.clip, self.flags, self.min_gap = min_count, clip, flags, min_gap
        self.trim = trim    # cut each column at this training quantile and its mirror image

    def fit(self, frame):
        self.columns = usable(frame, self.min_count)
        x = frame[self.columns]
        self.median = x.median()
        if self.trim is not None:
            self.low, self.high = x.quantile(self.trim), x.quantile(1 - self.trim)
        filled = self._fill(x)
        self.mean, self.sd = filled.mean(), filled.std(ddof=0).replace(0, 1)
        # optional yes/no columns that say a value was missing, for columns with many gaps
        gaps = x.isna().mean()
        self.flagged = [c for c in self.columns if self.flags and gaps[c] > self.min_gap]
        self.gap_mean = gaps[self.flagged]
        self.gap_sd = np.sqrt(self.gap_mean * (1 - self.gap_mean))
        return self

    def _fill(self, x):
        x = x.fillna(self.median)
        return x if self.trim is None else x.clip(self.low, self.high, axis=1)

    def transform(self, frame):
        raw = frame.reindex(columns=self.columns)
        x = self._fill(raw)
        # centre on the median so that a missing value contributes nothing to the risk
        out = np.clip(((x - self.median) / self.sd).to_numpy(float), -self.clip, self.clip)
        if not self.flagged:
            return out
        flag = ((raw[self.flagged].isna() - self.gap_mean) / self.gap_sd).to_numpy(float)
        return np.hstack([out, np.clip(flag, -self.clip, self.clip)])
