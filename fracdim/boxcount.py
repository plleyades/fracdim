"""Box-counting (Minkowski-Bouligand) fractal dimension.

Two details that separate this from a textbook implementation:

1. Grid alignment bias. A single grid placed at the origin overcounts when
   the object sits on box boundaries, which flattens the fitted slope at
   coarse scales. Every count here is averaged over random grid offsets.

2. Saturation. Once a box holds a single point, shrinking the box further
   stops adding occupied boxes and the curve flattens. Those scales are
   trimmed instead of being fitted as if they were part of the power law.
"""

from __future__ import annotations

import numpy as np

DEFAULT_OFFSETS = 8


def _as_points(data) -> np.ndarray:
    pts = np.asarray(data, dtype=float)
    if pts.ndim == 1:
        pts = pts[:, None]
    if pts.ndim != 2:
        raise ValueError("expected an (N, d) array of points")
    if pts.shape[0] < 2:
        raise ValueError("need at least two points")
    return pts


def _normalise(points: np.ndarray) -> np.ndarray:
    lo = points.min(axis=0)
    span = points.max(axis=0) - lo
    span[span == 0] = 1.0
    return (points - lo) / span.max()


def box_count(points, eps: float, offsets: int = 0, rng=None) -> float:
    """Occupied boxes of side ``eps``, optionally averaged over grid offsets."""
    pts = _as_points(points)
    if offsets <= 0:
        keys = np.floor(pts / eps).astype(np.int64)
        return float(len(np.unique(keys, axis=0)))

    rng = np.random.default_rng(0) if rng is None else rng
    dim = pts.shape[1]
    counts = []
    for _ in range(int(offsets)):
        shift = rng.random(dim) * eps
        keys = np.floor((pts + shift) / eps).astype(np.int64)
        counts.append(len(np.unique(keys, axis=0)))
    return float(np.mean(counts))


def local_slopes(eps, counts) -> np.ndarray:
    """Central-difference slope of log N against log 1/eps.

    A single fitted number can look convincing while the curve bends.
    These show the bend.
    """
    eps = np.asarray(eps, dtype=float)
    counts = np.asarray(counts, dtype=float)
    return np.gradient(np.log(counts), np.log(1.0 / eps))


def _longest_increasing_run(counts: np.ndarray):
    """Longest contiguous stretch where the count never stops growing."""
    best = (0, 0)
    start = 0
    for i in range(1, len(counts)):
        if counts[i] <= counts[i - 1]:
            if i - start > best[1] - best[0]:
                best = (start, i)
            start = i
    if len(counts) - start > best[1] - best[0]:
        best = (start, len(counts))
    return best


def _straightest_window(eps: np.ndarray, counts: np.ndarray, min_len: int = 6):
    """Pick the longest window whose log-log curve is straight."""
    lx = np.log(1.0 / eps)
    ly = np.log(counts)
    n = len(lx)

    def fit(start, length):
        xs = lx[start : start + length]
        ys = ly[start : start + length]
        coef = np.polyfit(xs, ys, 1)
        pred = np.polyval(coef, xs)
        ss_res = float(np.sum((ys - pred) ** 2))
        ss_tot = float(np.sum((ys - ys.mean()) ** 2))
        r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
        return float(coef[0]), r2

    for length in range(n, min_len - 1, -1):
        for start in range(0, n - length + 1):
            slope, r2 = fit(start, length)
            if r2 >= 0.9995:
                return start, start + length, slope, r2

    best = None
    for length in range(min(n, 12), min_len - 1, -1):
        for start in range(0, n - length + 1):
            slope, r2 = fit(start, length)
            if best is None or r2 > best[3]:
                best = (start, start + length, slope, r2)
    if best is None:
        raise ValueError("could not fit a straight window")
    return best


def box_dimension(
    points,
    scales=None,
    min_boxes: int = 10,
    max_frac: float = 0.5,
    offsets: int = DEFAULT_OFFSETS,
):
    """Estimate the box-counting dimension of a point set.

    Returns a dict with the fitted ``dimension``, the retained curve
    (``eps``, ``counts``), the ``slopes`` at each retained scale, the
    ``spread`` between the largest and smallest local slope, and ``ok``,
    which is False when the curve was not straight enough to trust.
    """
    pts = _normalise(_as_points(points))
    n = pts.shape[0]

    if scales is None:
        scales = np.logspace(np.log10(0.5), np.log10(1e-3), 40)

    eps = np.asarray(list(scales), dtype=float)
    counts = np.array([box_count(pts, float(e), offsets=offsets) for e in eps])

    ok = (counts >= min_boxes) & (counts <= max_frac * n)
    if ok.sum() < 4:
        raise ValueError(
            "not enough usable scales; pass more points or a wider `scales` range"
        )
    idx = np.flatnonzero(ok)
    eps = eps[idx[0] : idx[-1] + 1]
    counts = counts[idx[0] : idx[-1] + 1]

    lo, hi = _longest_increasing_run(counts)
    eps, counts = eps[lo:hi], counts[lo:hi]
    if len(eps) < 4:
        raise ValueError(
            "not enough usable scales; pass more points or a wider `scales` range"
        )

    lo, hi, slope, r2 = _straightest_window(eps, counts)
    eps, counts = eps[lo:hi], counts[lo:hi]

    slopes = local_slopes(eps, counts)
    spread = float(slopes.max() - slopes.min())

    return {
        "dimension": slope,
        "eps": eps,
        "counts": counts,
        "slopes": slopes,
        "spread": spread,
        "ok": bool(r2 >= 0.9995),
        "r2": r2,
        "points": int(n),
    }
