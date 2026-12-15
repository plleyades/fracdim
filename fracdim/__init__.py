"""fracdim: fractal dimensions with honest diagnostics.

Two families of estimator, both returning the scaling curve as well as the
number, because the number alone hides whether the scaling actually held.

    box_dimension   point sets, images, anything you can rasterise
    higuchi_fd      time series
    dfa_alpha       time series, long-range correlation exponent
"""

from .boxcount import box_count, box_dimension, local_slopes
from .higuchi import higuchi_fd
from .dfa import dfa_alpha

__all__ = [
    "box_count",
    "box_dimension",
    "local_slopes",
    "higuchi_fd",
    "dfa_alpha",
]
__version__ = "0.1.0"
