"""Higuchi fractal dimension of a time series (Higuchi 1988)."""

from __future__ import annotations

import numpy as np


def higuchi_fd(x, kmax: int = 20) -> float:
    """Higuchi dimension of a 1-D series.

    Near 1.0 for a smooth curve, near 2.0 for white noise.
    """
    x = np.asarray(x, dtype=float).ravel()
    n = x.size
    if n < 4:
        raise ValueError("series too short")
    kmax = int(min(kmax, n // 4))
    if kmax < 2:
        raise ValueError("series too short for kmax >= 2")

    ks, lengths = [], []
    for k in range(1, kmax + 1):
        lm = []
        for m in range(k):
            idx = np.arange(m, n, k)
            if idx.size < 3:
                continue
            total = np.abs(np.diff(x[idx])).sum()
            lm.append(total * (n - 1) / (k * idx.size * k))
        if lm:
            ks.append(k)
            lengths.append(float(np.mean(lm)))

    ks = np.asarray(ks, dtype=float)
    lengths = np.asarray(lengths)
    good = lengths > 0
    if good.sum() < 2:
        raise ValueError("degenerate series")
    return float(np.polyfit(np.log(1.0 / ks[good]), np.log(lengths[good]), 1)[0])
