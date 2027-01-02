"""Running the corrected model: the protocol driver and the output table."""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from bandsolver.cell import driver, output, protocol

from .model import CATH, MN, MO, P1, P2, PROBE, SO, TH, ZH, ZM, ZN, Model, sigmoid
from .params import Params

LIMIT = 1.0e-3        # a physical limit is reached within this fraction (see Stepper.limit_reason)
THETA_TOL = 1.0e-6    # a full (or empty) host is located to within this theta, as a cutoff to within EVENT_DV

COLUMNS = ("t_h", "V", "I_mAg", "mAhg", "step", "pH_cath", "pH_probe", "pH_anode", "Zn_cath_M", "Mn_cath_M",
           "S_cath_M", "vf_MnO2", "vf_ZMO", "vf_ZHS", "theta", "i_R1_mAg", "i_R2_mAg", "i_R3_mAg", "eps_cath")
PROFILE_VARS = ("pH", "Zn_M", "Mn_M", "S_M", "H_M", "Zn_free_M", "phi1", "phi2", "vf_ZHS", "vf_ZMO", "vf_MnO2", "theta",
                "eps")                                      # Model.profiles, less x_um


@dataclass
class Result:
    rows: list = field(default_factory=list)
    exit_reason: str = ""
    steps: int = 0
    final_state: Any = None
    states: list = field(default_factory=list)      # (t_h, state) at every row, with run(..., keep_states=True)
    columns: str = ""                               # the time-series columns to write ('' = all)
    profiles: list = field(default_factory=list)    # [(t [s], x [um], {variable: values})] (bandsolver.cell.output)
    profile_vars: tuple = ()

    @property
    def array(self) -> np.ndarray:
        return np.array(self.rows, dtype=float)

    def column(self, name: str) -> np.ndarray:
        return self.array[:, COLUMNS.index(name)]

    def write(self, path) -> None:
        chosen = output.choose(COLUMNS[1:], self.columns, "output column")
        keep = [0] + [COLUMNS.index(c) for c in chosen]          # the time always
        with open(path, "w") as fh:
            fh.write(" ".join(f"{COLUMNS[i]:>15}" for i in keep) + "\n")
            for r in self.rows:
                fh.write(" ".join(f"{int(r[i]):>15d}" if i == 4 else f"{r[i]:15.7E}" for i in keep) + "\n")


def write_profiles(path, var_names, profiles) -> None:
    """A header row, then one row per cell per profile time: t_h [h], x_um [um] and the variables, each ES15.7."""
    with open(path, "w") as fh:
        fh.write(" ".join(f"{c:>15}" for c in ("t_h", "x_um", *var_names)) + "\n")
        for t, x, vals in profiles:
            for j in range(len(x)):
                fh.write(" ".join(f"{v:15.7E}" for v in (t / 3600.0, x[j], *(vals[n][j] for n in var_names))) + "\n")


class Stepper(driver.Stepper):
    """The corrected model for bandsolver.cell.driver. Currents are in A, and in mA/g in the protocol."""
    first_search_step = 1.0e-3                                  # 1 mA/g, with i_scale = 1 A/g
    located_limits = ("insertion_full", "insertion_empty")      # see event_margin

    def __init__(self, p: Params, keep_states: bool = False):
        self.p = p
        self.mass = self.i_scale = p.mass
        self.limit_ends_run = self.cutoff_ends_run = p.end_on_cutoff
        self.keep_states, self.states = keep_states, []
        self.model = Model(p)
        m = self.model.mesh
        self.vol = m.area * m.dx
        self.c = m.region == CATH
        probe = np.flatnonzero(m.region == PROBE)
        self.i_probe = int(probe[len(probe) // 2]) if len(probe) else 0
        self.recorder = output.ProfileRecorder(p, PROFILE_VARS, self.profile, write_profiles)

    def steps(self):
        p = self.p
        return protocol.parse(p.steps, key="I", V_min=p.V_min, V_max=p.V_max) * p.cycles

    def current(self, rate):
        return rate * 1.0e-3 * self.mass

    def profile(self, x, free):
        prof = self.model.profiles(x, free)
        return prof.pop("x_um"), prof

    def initial_state(self):
        self.x0 = self.model.initial_state()
        return self.x0

    def newton_step(self, x, h, I):
        return self.model.newton_step(x, h, I)

    def voltage(self, x, I):
        return self.model.voltage(x, I)

    def limit_reason(self, x, I=0.0):
        """The physical limit a state has reached when a step at current I cannot be solved, or None.
        A full host limits a discharge (I > 0), an empty one a charge (I < 0)."""
        m, p = self.model, self.p
        c = self.c
        th = sigmoid(x[c, TH])
        x0 = self.x0
        if np.min(x[:, ZN]) < LIMIT * x0[:, ZN].min():
            return "zinc_depleted"
        if p.c_MnSO4 > 0 and np.min(x[:, MN]) < LIMIT * x0[:, MN].min():
            return "manganese_depleted"
        if p.R3_on and I > 0 and th.max() > 1.0 - LIMIT:
            return "insertion_full"
        if p.R3_on and I < 0 and th.min() < LIMIT:
            return "insertion_empty"
        if np.max(x[c, MO] + x[c, ZM]) < LIMIT * max(np.max(x0[c, MO] + x0[c, ZM]), 1e-300):
            return "dissolvable_mno2_exhausted"
        if np.min(m.porosity(x)[c]) < LIMIT:
            return "pores_clogged"
        return None

    def error_scale(self, x):
        """The scale of each variable for the adaptive driver's absolute tolerance (atol times it): 1 for the
        potentials [V] and the log-odds of theta; for a concentration or an amount, its largest magnitude on the
        mesh, at least 1e-3 of the initial sulfate concentration (smaller values are controlled absolutely)."""
        floor = 1.0e-3 * float(np.max(self.x0[:, SO]))
        s = np.maximum(np.max(np.abs(x), axis=0), floor)
        s[[P1, P2, TH]] = 1.0
        return np.broadcast_to(s, x.shape)

    def event_margin(self, x, I):
        """Distance to a full host on discharge (theta = 1 - LIMIT) or an empty one on charge (theta = LIMIT),
        scaled so that the driver's EVENT_DV is THETA_TOL in theta; negative once crossed, inf if none applies.
        When a run ends at a host limit, its last step is redone and stopped there: closer
        to the end the rate no longer depends on 1 - theta (or theta) and the voltage is not determined."""
        if not self.p.R3_on or I == 0:
            return math.inf
        th = sigmoid(x[self.c, TH])
        d = (1.0 - LIMIT) - th.max() if I > 0 else th.min() - LIMIT
        return d * driver.EVENT_DV / THETA_TOL

    def restart_arrays(self, x):
        return [("x", x), ("x0", self.x0)]

    def restart_state(self, arrays):
        self.x0 = arrays["x0"].copy()                # the limits stay measured against the first run's start
        return arrays["x"].copy()

    @staticmethod
    def finite(x):
        return bool(np.all(np.isfinite(x)))

    def row(self, t, x, mAhg, I, k):
        m, p = self.model, self.p
        if self.keep_states:
            self.states.append((t / 3600.0, x.copy()))
        free = m.free(x)
        self.recorder.row(t, x, free)
        c, vol = self.c, self.vol
        vc = vol[c]
        eps = m.porosity(x)

        def cmean(q):                       # volume average over the cathode
            return float(np.sum(vc * q) / np.sum(vc))

        i1, i2, i3, _ = m.reactions(x, free)
        to_mAg = 1.0e3 / p.mass
        return (t / 3600.0, m.voltage(x, I), I * 1.0e3 / p.mass, mAhg, k,
                -np.log10(cmean(free[c, 0])), -np.log10(free[self.i_probe, 0]), -np.log10(free[0, 0]),
                cmean(x[c, ZN]) * 1e3, cmean(x[c, MN]) * 1e3, cmean(x[c, SO]) * 1e3,
                cmean(x[c, MO] * m.V_MO), cmean(x[c, ZM] * m.V_ZM), cmean(x[c, ZH] * m.V_ZH),
                cmean(sigmoid(x[c, TH])),
                float(np.sum(vc * i1)) * to_mAg, float(np.sum(vc * i2)) * to_mAg, float(np.sum(vc * i3)) * to_mAg,
                cmean(eps[c]))


def run(p: Params, *, max_steps=None, keep_states=False) -> Result:
    """Run the protocol. keep_states=True also keeps the full state at every output row (Result.states);
    Model(p).profiles(state) turns one into profiles across the cell."""
    st = Stepper(p, keep_states)
    r = driver.run(st, program="znmno2-model", model="corrected", result=Result(), max_steps=max_steps)
    r.columns = p.columns
    st.recorder.finish(r, p.profile_file, lambda r: st.model.free(r.final_state))
    r.states = st.states
    return r
