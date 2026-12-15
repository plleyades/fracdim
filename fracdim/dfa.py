"""Detrended fluctuation analysis."""

from __future__ import annotations

import numpy as np


def dfa_alpha(x, scales=None) -> float:
    """DFA exponent.

    0.5 uncorrelated, 1.0 pink noise, >1 long-range correlated.
    """
    x = np.asarray(x, dtype=float).ravel()
    n = x.size
    if n < 16:
        raise ValueError("series too short")

    y = np.cumsum(x - x.mean())

    if scales is None:
        scales = np.unique(
            np.round(np.logspace(np.log10(6), np.log10(max(n // 6, 8)), 14)).astype(int)
        )

    ss, ff = [], []
    for s in scales:
        nbox = n // s
        if nbox < 2:
            continue
        resid = []
        for i in range(nbox):
            seg = y[i * s : (i + 1) * s]
            t = np.arange(s)
            coef = np.polyfit(t, seg, 1)
            resid.append(np.mean((seg - np.polyval(coef, t)) ** 2))
        f = float(np.sqrt(np.mean(resid)))
        if f > 0:
            ss.append(int(s))
            ff.append(f)

    if len(ss) < 2:
        raise ValueError("not enough scales")
    return float(np.polyfit(np.log(ss), np.log(ff), 1)[0])
