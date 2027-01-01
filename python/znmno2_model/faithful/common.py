"""What the two faithful ports share: arithmetic as the original programs do it, the pH spline, and the parts of
the programs that are the same in both lines (mesh, run state, current ramp, output timing)."""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np

from .. import tables
from .constants import f32

F32 = np.float32
ONE_SIXTH_SP = f32(1.0 / 6.0)
FD = f32(0.001)
ZN_REF = f32(0.001)


def _exp(x: float) -> float:
    """exp with IEEE semantics (libm's exp; +inf on overflow, as in Fortran)."""
    try:
        return math.exp(x)
    except OverflowError:
        return math.inf


def _log(x: float) -> float:
    """log with IEEE semantics: -inf at 0, NaN for negative or NaN arguments."""
    if x > 0.0:
        return math.log(x)
    if x == 0.0:
        return -math.inf
    return math.nan


def _log10(x: float) -> float:
    if x > 0.0:
        return math.log10(x)
    if x == 0.0:
        return -math.inf
    return math.nan


def _pow(x: float, y: float) -> float:
    """x**y for real y with IEEE semantics (libm's pow; inf/NaN instead of exceptions or complex)."""
    try:
        return math.pow(x, y)
    except OverflowError:
        return math.inf if (x > 0 or float(y).is_integer() and int(y) % 2 == 0) else -math.inf
    except ValueError:
        if x == 0.0 and y < 0:
            return math.inf
        return math.nan


class Stop(Exception):
    """The original program executed STOP (or EXIT) here; the message is what it printed."""


def powi(x, n: int):
    """x**n for a constant integer n as gcc evaluates it (repeated squaring)."""
    r = 1.0 if not isinstance(x, np.floating) else x.dtype.type(1.0)
    while n:
        if n & 1:
            r = r * x
        x = x * x
        n >>= 1
    return r


# ---------------------------------------------------------------------------------------- pH spline
_ZN_PTS, _MN_PTS, _COEF = tables.ph_spline()


def _log10f(x: np.float32) -> np.float32:
    return F32(_log10(float(x)))


def _basis(i: int, k: int, x: np.float32, t) -> np.float32:
    """Recursive B-spline basis (1-based knot index i), in single precision."""
    if i + k > len(t):                            # the original reads past the knot array here
        if x != x:
            return F32("nan")                     # NaN input: NaN whatever it reads
        raise Stop(f"pH spline knot read out of bounds (t({i + k})): not reproducible")
    if k == 1:
        return F32(1.0) if (t[i - 1] <= x and x < t[i]) else F32(0.0)
    a = (x - t[i - 1]) / (t[i + k - 2] - t[i - 1]) if t[i + k - 2] != t[i - 1] else F32(0.0)
    b = (t[i + k - 1] - x) / (t[i + k - 1] - t[i]) if t[i + k - 1] != t[i] else F32(0.0)
    return a * _basis(i, k - 1, x, t) + b * _basis(i + 1, k - 1, x, t)


def _bisect(x, arr) -> int:
    low, high = 1, len(arr)
    while low < high:
        mid = (low + high) // 2
        if x < arr[mid - 1]:
            high = mid
        else:
            low = mid + 1
    return low


def _find_interval(x, knots) -> int:
    n = len(knots)
    return max(min(_bisect(x, knots) - 1, n - 2), 0)


def manual_spline(conc1: np.float32, conc2: np.float32) -> np.float32:
    zn, mn = conc2, conc1                     # flipped on purpose in the original
    lg_zn, lg_mn = _log10f(zn), _log10f(mn)
    kx = ky = 3
    ix, iy = _find_interval(lg_zn, _ZN_PTS), _find_interval(lg_mn, _MN_PTS)
    bx = [(_basis(ix - kx + i, kx + 1, lg_zn, _ZN_PTS) if 1 <= ix - kx + i <= 153 - kx else F32(0.0)) for i in range(kx + 1)]
    by = [(_basis(iy - ky + i, ky + 1, lg_mn, _MN_PTS) if 1 <= iy - ky + i <= 153 - ky else F32(0.0)) for i in range(ky + 1)]
    ph = F32(0.0)
    for i in range(1, 5):
        for j in range(1, 5):
            ci, cj = ix - kx + i - 1, iy - ky + j - 1
            if 1 <= ci <= 149 and 1 <= cj <= 149:
                ph = ph + _COEF[ci - 1, cj - 1] * bx[i - 1] * by[j - 1]
    return ph


class Program:
    """Base of the two lines. A line sets k (constants), v (derived values), N, NJ, S and header."""
    header: str

    def _start(self, solve):
        """The run state at time 0; `solve` solves the block system of a step (A, B, D, G)."""
        self.solve = solve
        self.time = 0.0
        self.delT = self.k.delT_nominal
        self.current = 0.0
        self.c_density = 0.0
        self.c_specific = 0.0
        self.mAhg = 0.0
        self.state = "D" if self.v["current"] >= 0.0 else "C"
        self.anode_pot = 0.0
        self.ramp_on = True
        self.ramp_count = 0
        self.ramp_initial = 0.0
        self.ramp_target = self.v["ramp_current_target"]
        self.last_write_time = 0                  # implicitly INTEGER in the original (D-4 pattern)
        self.delC = np.zeros((self.NJ, self.N))
        self.rows: list[str] = [self.header]

    def _mesh(self):
        NJ, S = self.NJ, self.S
        len_sep, xmax = self.v["len_sep"], self.v["xmax"]
        h_sep = len_sep / float(S - 2)
        h_cath = xmax / float(NJ - S - 1)
        xx, delx = np.zeros(NJ), np.zeros(NJ)
        for j in range(1, NJ + 1):
            if j == 1:
                x = 0.0
            elif j < S:
                x = h_sep * float(j - 1) - h_sep / 2.0
            elif j == S:
                x = len_sep
            elif j == NJ:
                x = xmax + len_sep
            else:
                x = len_sep + h_cath * float(j - S) - h_cath / 2.0
            xx[j - 1] = x
        for j in range(2, NJ):
            if j < S:
                delx[j - 1] = h_sep
            elif j > S:
                delx[j - 1] = h_cath
        delx[0] = delx[S - 1] = delx[NJ - 1] = 0.0
        self.xx, self.delx = xx, delx

    def zn_anode_pot(self, c_zn):
        k = self.k
        return f32(-0.762) + (k.Rigc * k.Temp / (2.0 * k.Fconst)) * _log(c_zn / ZN_REF)

    # ------------------------------------------------------------------ output
    def _mean_div(self, arr):
        """SUM(x(a:b)/n) over the cathode's inner nodes: divide each, then add in order."""
        n = self.NJ - self.S - 1
        acc = 0.0
        for i in range(self.S, self.NJ - 1):
            acc = acc + arr[i] / n
        return acc

    def _sum_div(self, vals):
        """SUM(x(a:b))/n."""
        acc = 0.0
        for x in vals:
            acc = acc + x
        return acc / (self.NJ - self.S - 1)

    def _write_now(self):
        self.write_row()
        self.last_write_time = int(self.time)

    def _write_if_due(self):
        if (self.time - self.k.write_time_density) >= self.last_write_time:
            self._write_now()

    def write(self, path):
        Path(path).write_text("\n".join(self.rows) + "\n")

    # ------------------------------------------------------------------ main loop
    def current_ramp(self):
        if self.ramp_on:
            if self.ramp_count == 0:
                self.ramp_initial = self.current
            self.delT = self.k.ramp_delT
            self.current = (float(self.ramp_count) * (self.ramp_target - self.ramp_initial) / float(self.k.ramp_iters)) \
                + self.ramp_initial
            self.ramp_count += 1
            if self.ramp_count == self.k.ramp_iters:
                self.current = self.ramp_target
                self.ramp_on = False
                self.ramp_count = 0
                self.delT = self.k.delT_nominal
        self.c_density = self.current / self.v["Area_CS"]
        self.c_specific = self.current / self.v["AM_Grams"]
        if self.current > 1.0e-10:
            self.state = "D"
        elif self.current <= -1.0e-10:
            self.state = "C"
        else:
            self.state = "R"

    def _nan_exit(self):
        """The original's exit on a NaN, or None."""
        if np.isnan(self.c).any():
            return "NaN in cprev"
        if np.isnan(self.delC).any():
            return "NaN in delC"
        if any(np.isnan(x).any() for x in self.last_coeffs):
            return "NaN in coefficients"
        return None

    def _count_charge(self):
        self.time = self.time + self.delT
        if self.state == "D":
            self.mAhg = self.mAhg + 1000.0 * self.c_specific * self.delT / 3600.0
        elif self.state == "C":
            self.mAhg = self.mAhg - 1000.0 * self.c_specific * self.delT / 3600.0
