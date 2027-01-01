![tests](https://github.com/plleyades/fracdim/actions/workflows/tests.yml/badge.svg)

# fracdim

Fractal dimension estimators that return the **scaling curve**, not only the number.

A box-counting dimension is a slope. Any slope can be fitted. Whether that
slope means anything depends on whether the log-log curve was a straight line
over the range you fitted, and most implementations never show you that.

This one does. Every call returns the curve, the local slope at each scale,
the fit quality, and a flag saying whether to trust the answer.

## What it measures

| function | input | returns |
|---|---|---|
| `box_dimension` | point cloud, shape `(N, d)` | Minkowski-Bouligand dimension |
| `higuchi_fd` | 1-D series | Higuchi dimension (1988) |
| `dfa_alpha` | 1-D series | detrended fluctuation exponent |

## Install

```bash
pip install -e .
```

## Use

```python
from fracdim import box_dimension

res = box_dimension(points)          # (N, 2) or (N, 3) array
print(res["dimension"])              # the number
print(res["r2"])                     # how straight the curve was
print(res["ok"])                     # False means: do not quote this
print(res["slopes"])                 # local slope at every retained scale
```

```bash
fracdim box sierpinski
fracdim series white --json
```

## Examples

`examples/percolation/` measures the box-counting dimension of the percolation
cluster at criticality, where theory gives 91/48 = 1.896, and shows how far
finite-size effects push the estimate below it. See
[examples/percolation/README.md](examples/percolation/README.md).

## Calibration

Measured against objects whose dimension is known exactly.
Reproduce with `PYTHONPATH=. python examples/demo.py`.

| object | measured | exact | error |
|---|---|---|---|
| line | 0.9807 | 1.0000 | -0.019 |
| filled square | 1.8957 | 2.0000 | -0.104 |
| Sierpinski triangle | 1.5404 | 1.5850 | -0.045 |
| Koch curve | 1.1781 | 1.2619 | -0.084 |
| 2-D Brownian path | 1.5883 | 2.0000 | -0.412 |

## Known limitations, stated honestly

**Every measurement here reads low.** Box counting needs two or three decades
of scaling to converge. Most real objects give about one, and the shortfall
lands as a systematic underestimate. The bias is smallest for objects that are
already close to a straight line (the line is off by 0.02) and largest for
objects whose scaling range is narrow (the Brownian path is off by 0.41).

**A single number is a simplification.** Real biological and geophysical
objects are multifractal: they have a spectrum of local dimensions, not one.
Quoting a single value is already an approximation.

**Grid alignment matters.** A grid pinned at the origin overcounts when the
object sits on box boundaries, which flattens the fitted slope at coarse
scales. Every count here is averaged over 8 random grid offsets.

**Saturation matters.** Once a box holds one point, shrinking further adds no
boxes and the curve flattens. Those scales are trimmed, and the fit is taken
over the longest window that is actually straight.

## Layout

```
.github/
  workflows/tests.yml        pytest on push and on pull requests
examples/
  demo.py                    the calibration table above
  percolation/
    percolation.py           box counting at the percolation threshold
    README.md                question, results, method, known limits
    figures/                 four figures referenced by that README
fracdim/
  __init__.py                public surface, the exported functions
  boxcount.py                box counting with offset averaging and window selection
  higuchi.py                 Higuchi dimension
  dfa.py                     detrended fluctuation analysis
  generators.py              objects with known analytic dimension
  cli.py                     command line entry point
  __main__.py                so that `python -m fracdim` works
tests/
  test_fracdim.py            13 tests, every one checked against an analytic value
LICENSE
README.md
pyproject.toml
```

## Reference

Higuchi, T. (1988). Approach to an irregular time series on the basis of the
fractal theory. *Physica D* 31, 277-283.
