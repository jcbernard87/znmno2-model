"""The block-tridiagonal solve used by the faithful ports: bandsolver's legacy pivot.

It follows the original programs' BAND/MATINV, but the compiled bandsolver may use fused multiply-adds, which
the originals do not: over full runs the output has the same rows and exit, with values within 1e-9 relative of
the original's (measured), not byte for byte. A bandsolver built with -ffp-contract=off reproduces the originals
byte for byte, as do the Fortran and C++ programs. The models take another solver as their `solve` argument.
"""
from __future__ import annotations

import bandsolver
import numpy as np


def solve(A, B, D, G):
    try:
        return bandsolver.solve(A, B, D, G, pivot="legacy", singular="exact")
    except bandsolver.NonFiniteError:
        return np.full(G.shape, np.nan)       # the original propagates NaN; the run then ends on it
