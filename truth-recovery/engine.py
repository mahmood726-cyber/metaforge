"""truth-recovery/engine.py — thin re-export of metaforge's OWN pooling
functions, used by the truth-recovery harness.

This file is ADDITIVE. It does not modify the app. It imports the exact,
unmodified pooling primitives from `metaforge.common` (the same code the
shipped engine runs) so the known-truth benchmark measures the real engine,
not a re-implementation.

The pooling entrypoint `pool_inverse_variance(yis, vis, tau2_method, knha)`
already takes pure (effect, variance) lists with no DOM / I/O dependency,
so no stubbing is required.
"""
import os
import sys

# Make the repo root importable when this file is run directly.
_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from metaforge.common import (          # noqa: E402  (verbatim engine import)
    pool_inverse_variance,
    tau2_paule_mandel,
    tau2_dersimonian_laird,
    tau2_reml,
    t_ppf975,
    Z975,
    Pool,
)

__all__ = [
    "pool_inverse_variance",
    "tau2_paule_mandel",
    "tau2_dersimonian_laird",
    "tau2_reml",
    "t_ppf975",
    "Z975",
    "Pool",
]
