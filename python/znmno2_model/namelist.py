"""Reader for the shared input file (a Fortran namelist subset).

The Fortran and C++ ports will read the same file. Supported syntax:

    ! comment
    &group
      name = 1.0d-3, other = 22   ! comments after values
      mode = 'faithful'
    /

Values are integers, reals (e/E/d/D exponents), quoted strings, or .true./.false.
Names are case-insensitive. Arrays and repeat counts are not supported. Anything else in the file is an error.
"""
from __future__ import annotations

import math
import re
from dataclasses import fields
from numbers import Integral, Real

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

_GROUP = re.compile(r"""\s*&(\w*)((?:'[^']*'|"[^"]*"|[^&/'"])*)(/?)""")   # a '/' inside quotes is text
_ENTRY = re.compile(r"""[\s,]*(\w+)\s*=\s*('[^']*'|"[^"]*"|[^\s,='"]+)(?=[\s,]|$)""")


def _strip_comments(text: str) -> str:
    out, quote, comment = [], None, False
    for ch in text:
        if comment:
            comment = ch != "\n"
        elif quote:
            if ch == quote:
                quote = None
        elif ch in "'\"":
            quote = ch
        elif ch == "!":
            comment = True
        if not comment:
            out.append(ch)
    return "".join(out)


def _value(raw: str):
    if raw[0] in "'\"":
        return raw[1:-1]
    low = raw.lower()
    if low in (".true.", "t", ".t."):
        return True
    if low in (".false.", "f", ".f."):
        return False
    if "_" in raw:                       # Python's 1_000 is no Fortran number
        raise ValueError
    try:
        return int(raw)
    except ValueError:
        return float(low.replace("d", "e"))


def parse(text: str) -> dict:
    """Parse namelist text into {group: {name: value}} with lower-case keys. Anything but closed groups of
    `name = value` entries is an error."""
    body = _strip_comments(text)
    out: dict = {}
    pos = 0
    while m := _GROUP.match(body, pos):
        pos = m.end()
        group, content = m.group(1).lower(), m.group(2)
        if group in out:
            raise ValueError(f"namelist group &{group} appears twice")
        if not m.group(3):
            raise ValueError(f"namelist group &{group} has no closing /")
        entries, last, at = {}, f"&{group}", 0
        while e := _ENTRY.match(content, at):
            at = e.end()
            last = e.group(1).lower()
            if last in entries:
                raise ValueError(f"'{last}' appears twice in &{group}")
            try:
                entries[last] = _value(e.group(2))
            except ValueError:
                raise ValueError(f"'{last}' in &{group}: cannot read {e.group(2)}") from None
        if rest := content[at:].strip(" ,\t\r\n"):
            raise ValueError(f"&{group}: expected name = value after {last}, got {rest.splitlines()[0]!r}")
        out[group] = entries
    if rest := body[pos:].strip():
        raise ValueError(f"text outside a namelist group: {rest.splitlines()[0]!r}")
    return out


def typed(val, kind, name: str):
    """val as a setting of type kind. Another type is an error: int() would cut 50.7, and bool('false') is True."""
    kind = getattr(kind, "__name__", kind)
    number = isinstance(val, Real) and not isinstance(val, bool)
    ok, what, convert = {
        "int": (number and isinstance(val, Integral), "an integer", int),
        "str": (isinstance(val, str), "a quoted string", str),
        "bool": (isinstance(val, bool), ".true. or .false.", bool),
    }.get(kind, (number and math.isfinite(val), "a finite number", float))
    if not ok:
        raise ValueError(f"'{name}' must be {what}, got {val!r}")
    return convert(val)


def load(path) -> tuple[Params, dict]:
    """Read an input file; return (Params, extra) where extra holds non-model settings (output file)."""
    with open(path) as fh:
        data = parse(fh.read())
    known = {g: {n.lower(): n for n in names} for g, names in GROUPS.items()}
    values, extra = {}, {}
    for group, entries in data.items():
        if group not in known:
            raise ValueError(f"unknown namelist group &{group}")
        for key, val in entries.items():
            if key not in known[group]:
                raise ValueError(f"unknown name {key!r} in &{group}")
            name = known[group][key]
            if name in EXTRA:
                extra[name] = typed(val, str, name)
            else:
                values[name] = val
    types = {f.name: f.type for f in fields(Params)}
    values = {name: typed(val, types[name], name) for name, val in values.items()}
    return Params(**values), extra
