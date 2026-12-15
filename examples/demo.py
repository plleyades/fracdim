"""Run every estimator on every known object and print the error.

    PYTHONPATH=. python examples/demo.py
"""

import numpy as np

from fracdim import box_dimension
from fracdim import generators

LOG3_LOG2 = np.log(3) / np.log(2)
LOG4_LOG3 = np.log(4) / np.log(3)

CASES = [
    ("line", generators.line(4000), 1.0),
    ("square", generators.square_grid(128), 2.0),
    ("sierpinski", generators.sierpinski(8), LOG3_LOG2),
    ("koch", generators.koch(6), LOG4_LOG3),
    ("brownian", generators.brownian(20000, seed=3), 2.0),
]

print(f"{'object':<12}{'measured':>10}{'expected':>10}{'error':>9}{'spread':>9}  scaling")
print("-" * 62)
for name, pts, expected in CASES:
    r = box_dimension(pts)
    err = r["dimension"] - expected
    print(
        f"{name:<12}{r['dimension']:>10.4f}{expected:>10.4f}{err:>+9.4f}"
        f"{r['spread']:>9.4f}  {'ok' if r['ok'] else 'BENDS'}"
    )
