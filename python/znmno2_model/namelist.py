"""Reader for the shared input file (a Fortran namelist subset, read by bandsolver.cell.namelist).

The Fortran program reads the same file with native NAMELIST input, and the C++ program uses an equivalent parser.
"""
from __future__ import annotations

from dataclasses import fields

from bandsolver.cell.namelist import parse, settings

from .params import Params

GROUPS = {
    "run": ["mode", "data_dir"],             # read by the Fortran and C++ programs; Python runs mode = 'corrected'
    "cell": ["A_cell", "L_probe", "eps_probe", "tau_probe", "L_sep", "eps_sep", "tau_factor_sep",
             "bruggeman_sep", "L_cath", "eps_cath", "tau_factor_cath", "bruggeman_cath", "n_probe", "n_sep",
             "n_cath", "sigma"],
    "solids": ["vf_MnO2", "vf_ZMO", "vf_host", "vf_ZHS", "M_MnO2", "rho_MnO2", "rho_ZMO", "rho_host", "M_ZHS",
               "rho_ZHS", "r_MnO2", "r_ZMO", "r_host", "r_ZHS", "z_ZMO", "zmin", "zmax", "theta0", "mass_AM"],
    "electrolyte": ["c_ZnSO4", "c_MnSO4", "c_H2SO4", "D_Zn", "D_Mn", "D_SO4", "D_H"],
    "reactions": ["U1", "k1", "alpha1", "U2", "k2", "alpha2", "a_seed_R2", "k3", "alpha3", "V_at_zmin",
                  "V_at_zmax", "c_ref3", "k_an", "alpha_an", "logK_ZHS", "k_ZHS", "a_seed_ZHS"],
    "options": ["ph_mode", "pH_fixed", "species", "transport", "basis", "R1_on", "R2_on", "R3_on", "zhs",
                "zhs_nucleation", "ZnO_on", "ZnOH2_on", "logK_ZnO", "logK_ZnOH2", "k_ZnO", "k_ZnOH2", "M_ZnO",
                "rho_ZnO", "M_ZnOH2", "rho_ZnOH2", "r3_ocp", "r3_end_width", "U3_nernst", "logk_file", "equilibria_db",
                "D_OH",
                "D_HSO4", "D_complex", "zmc_transfer", "k_transfer", "z_transfer"],
    "constants": ["R", "T", "F"],
    "protocol": ["steps", "cycles", "end_on_cutoff", "V_min", "V_max"],
    "numerics": ["dt", "newton_tol", "newton_max_iter", "dt_mode", "rtol", "atol", "dt_min", "dt_max"],
    "output": ["file", "write_interval", "restart_read", "restart_write", "columns", "profile_file", "profile_vars",
               "profile_every", "profile_times"],
}

EXTRA = ("file", "mode", "data_dir")        # settings that are not model parameters


def load(path) -> tuple[Params, dict]:
    """Read an input file; return (Params, extra) where extra holds non-model settings (output file)."""
    with open(path) as fh:
        values, extra = settings(parse(fh.read()), GROUPS, {f.name: f.type for f in fields(Params)}, EXTRA)
    return Params(**values), extra
