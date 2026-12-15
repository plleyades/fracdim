"""Every test compares against an analytically known dimension.

That is the point of the project: a number you can check.
Tolerances come from the measured bias in README.md, not from what would
look good.
"""

import numpy as np
import pytest

from fracdim import box_dimension, dfa_alpha, higuchi_fd
from fracdim import generators
from fracdim.boxcount import local_slopes

LOG3_LOG2 = np.log(3) / np.log(2)   # 1.5849625...
LOG4_LOG3 = np.log(4) / np.log(3)   # 1.2618595...


@pytest.mark.parametrize(
    "name,points,expected,tol",
    [
        ("line", generators.line(4000), 1.0, 0.05),
        ("square", generators.square_grid(128), 2.0, 0.16),
        ("sierpinski", generators.sierpinski(8), LOG3_LOG2, 0.08),
        ("koch", generators.koch(6), LOG4_LOG3, 0.12),
    ],
)
def test_box_dimension_matches_analytic(name, points, expected, tol):
    res = box_dimension(points)
    assert abs(res["dimension"] - expected) < tol, (
        f"{name}: got {res['dimension']:.4f}, expected {expected:.4f} +-{tol}"
    )


def test_brownian_path_is_near_two_but_biased_low():
    """A 2-D Brownian path is analytically dimension 2.

    Box counting at finite N reads low, and the README says so. The test
    pins the bias so a regression makes it obvious.
    """
    res = box_dimension(generators.brownian(20000, seed=3))
    assert 1.4 < res["dimension"] < 2.05


def test_returns_the_curve_not_only_the_number():
    res = box_dimension(generators.koch(5))
    for key in ("dimension", "eps", "counts", "slopes", "spread", "ok", "r2"):
        assert key in res
    assert len(res["eps"]) == len(res["counts"]) == len(res["slopes"])


def test_local_slopes_recovers_a_pure_power_law():
    eps = np.logspace(-1, -3, 12)
    counts = eps ** -1.5
    assert np.allclose(local_slopes(eps, counts), 1.5, atol=1e-6)


def test_local_slopes_reports_a_bend():
    eps = np.logspace(-1, -3, 12)
    saturating = 1000.0 / (1.0 + (eps / 0.01) ** -1.5)
    s = local_slopes(eps, saturating)
    assert s.max() - s.min() > 0.3


def test_higuchi_white_noise_is_near_two():
    rng = np.random.default_rng(0)
    d = higuchi_fd(rng.normal(size=4096))
    assert 1.8 < d < 2.05


def test_higuchi_sine_is_near_one():
    t = np.linspace(0, 200, 4096)
    d = higuchi_fd(np.sin(t))
    assert 0.9 < d < 1.2


def test_dfa_white_noise_is_half():
    rng = np.random.default_rng(1)
    a = dfa_alpha(rng.normal(size=8192))
    assert 0.4 < a < 0.65


def test_dfa_on_a_random_walk_is_above_one():
    rng = np.random.default_rng(2)
    walk = np.cumsum(rng.normal(size=8192))
    a = dfa_alpha(walk)
    assert 1.2 < a < 1.9


def test_rejects_nonsense_input():
    with pytest.raises(ValueError):
        box_dimension(np.zeros((1, 2)))
    with pytest.raises(ValueError):
        higuchi_fd(np.array([1.0, 2.0]))
