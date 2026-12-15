"""Objects with a known analytic dimension, for tests and examples."""

from __future__ import annotations

import numpy as np


def line(n: int = 4000) -> np.ndarray:
    """Straight segment: dimension 1."""
    t = np.linspace(0, 1, n)
    return np.column_stack([t, np.zeros_like(t)])


def square_grid(n_side: int = 64) -> np.ndarray:
    """Filled square: dimension 2."""
    g = np.linspace(0, 1, n_side)
    xx, yy = np.meshgrid(g, g)
    return np.column_stack([xx.ravel(), yy.ravel()])


def sierpinski(levels: int = 9) -> np.ndarray:
    """Sierpinski triangle: dimension log(3)/log(2) = 1.58496..."""
    pts = np.array([[0.0, 0.0], [1.0, 0.0], [0.5, np.sqrt(3) / 2]])
    out = pts.copy()
    for _ in range(levels):
        out = np.vstack([(out + p) / 2 for p in pts])
    return out


def koch(n_levels: int = 6) -> np.ndarray:
    """Koch curve: dimension log(4)/log(3) = 1.26186..."""
    pts = np.array([[0.0, 0.0], [1.0, 0.0]])
    for _ in range(n_levels):
        new = [pts[0]]
        for a, b in zip(pts[:-1], pts[1:]):
            d = (b - a) / 3.0
            p1 = a + d
            p2 = a + 2 * d
            ang = np.pi / 3
            rot = np.array(
                [[np.cos(ang), -np.sin(ang)], [np.sin(ang), np.cos(ang)]]
            )
            peak = p1 + rot @ d
            new.extend([p1, peak, p2])
        new.append(pts[-1])
        pts = np.asarray(new)
    return pts


def brownian(n: int = 20000, seed: int = 1) -> np.ndarray:
    """2-D Brownian path: dimension 2 (analytic)."""
    rng = np.random.default_rng(seed)
    steps = rng.normal(size=(n, 2))
    return np.cumsum(steps, axis=0)
