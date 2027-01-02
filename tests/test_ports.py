"""The Fortran and C++ programs against each other and against the Python package.

The programs are found at build/fortran/znmno2_f and build/cpp/znmno2_cpp (cmake -S . -B build && cmake
--build build), or at $ZNMNO2_FORTRAN and $ZNMNO2_CPP; tests of a missing program are skipped.

Corrected model: the Fortran and C++ output tables are byte-identical (macOS, Windows; on Linux they differ
only in round-off of near-zero values), and agree with Python to the printed precision. Faithful ports: Fortran
and C++ are byte-identical to each other (and, with ZNMNO2_ORACLE set, to the original programs' outputs); they
agree with the Python faithful port over its first 1,100 steps.
"""
import csv
import dataclasses
import hashlib
import importlib.util
import os
import platform
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from znmno2_model.namelist import EXTRA, GROUPS
from znmno2_model.params import Params

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "python" / "znmno2_model" / "data"
PROGRAMS = {"fortran": Path(os.environ.get("ZNMNO2_FORTRAN", ROOT / "build" / "fortran" / "znmno2_f")),
            "cpp": Path(os.environ.get("ZNMNO2_CPP", ROOT / "build" / "cpp" / "znmno2_cpp"))}
ORACLE = os.environ.get("ZNMNO2_ORACLE")
# platforms where the Fortran and C++ tables were found byte-identical (macOS: gfortran/clang; Windows: MinGW)
EXACT = platform.system() in ("Darwin", "Windows")


def _program(lang):
    exe = PROGRAMS[lang]
    if not exe.exists():
        pytest.skip(f"{exe} not built")
    return exe


def _lit(v):
    if isinstance(v, bool):
        return ".true." if v else ".false."
    if isinstance(v, str):
        return f"'{v}'"
    return repr(v)


def _input(path, out, over, mode="corrected", faithful=None):
    unplaced = set(over) - {n for names in GROUPS.values() for n in names}
    if unplaced:                                   # a value no group takes would silently not reach the program
        raise KeyError(f"not input names: {sorted(unplaced)}")
    lines = [f"&run mode = '{mode}', data_dir = '{DATA}' /"]
    if faithful:
        lines.append("&faithful " + ", ".join(f"{k} = {v}" for k, v in faithful.items()) + " /")
    for g, names in GROUPS.items():
        items = [f"{n} = {_lit(over[n])}" for n in names if n in over]
        if g == "output":
            items = [f"file = '{out}'"] + items
        if items:
            lines.append(f"&{g}\n  " + ",\n  ".join(items) + "\n/")
    path.write_text("\n".join(lines) + "\n")


def _run(exe, inp):
    r = subprocess.run([str(exe), str(inp)], capture_output=True, text=True, cwd=ROOT, timeout=1800)
    assert r.returncode == 0, r.stdout + r.stderr
    return r.stdout


# ---------------------------------------------------------------------- parameters
def _defaults_from(path, pattern):
    return {m.group(1): m.group(2) for m in re.finditer(pattern, path.read_text(encoding="utf-8"), re.M)}


def _same(py, text):
    if isinstance(py, bool):
        return text.strip(".").lower() == str(py).lower()
    if isinstance(py, str):
        return text.strip("'\"") == py
    return float(text.replace("_dp", "")) == float(py)


def test_fortran_and_cpp_parameters_match_python():
    """Every parameter, with the same default, in fortran/params.f90 and in cpp/znmno2.cpp's Params."""
    d = Params()
    names = [f.name for f in dataclasses.fields(Params)]
    f90 = _defaults_from(ROOT / "fortran" / "params.f90",
                         r"^\s+(?:real\(dp\)|integer|logical|character\(len=\d+\)) :: (\w+) = ('[^']*'|\S+)")
    cpp = _defaults_from(ROOT / "cpp" / "znmno2.cpp", r"^    (?:double|int|bool|std::string) (\w+) = ([^;]+);")
    for n in names:
        assert n in f90 and _same(getattr(d, n), f90[n]), f"fortran default of {n}"
        assert n in cpp and _same(getattr(d, n), cpp[n]), f"C++ default of {n}"
    groups = dict(re.findall(r'\{"(\w+)", "(\w+)"\}', (ROOT / "cpp" / "znmno2.cpp").read_text(encoding="utf-8")))
    for g, ns in GROUPS.items():
        for n in ns:
            if n not in EXTRA:
                assert groups.get(n.lower()) == g, f"C++ group of {n}"


# ---------------------------------------------------------------------- corrected model
FAST = dict(n_probe=4, n_sep=6, n_cath=8, steps="cc I=200 t=1800; rest t=600", dt=30.0)
CASES = {
    "default": {}, "no_probe": dict(L_probe=0.0), "ph_zhs_equilibrium": dict(ph_mode="zhs_equilibrium"),
    "ph_fixed": dict(ph_mode="fixed"), "ph_spline": dict(ph_mode="spline"), "no_H": dict(species="no_H"),
    "quasi": dict(transport="quasi"), "totals": dict(basis="totals"), "zhs_equilibrium": dict(zhs="equilibrium"),
    "zhs_lumped": dict(zhs="lumped"), "zhs_off": dict(zhs="off"), "nucleation": dict(zhs_nucleation=1.05),
    "zno": dict(ZnO_on=True, logK_ZnO=8.0), "znoh2": dict(ZnOH2_on=True, logK_ZnOH2=8.0),
    "r3_nernst": dict(r3_ocp="nernst"), "r3_spline": dict(r3_ocp="spline"),
    "r1_r2_off": dict(R1_on=False, R2_on=False), "acid": dict(c_H2SO4=0.1),
    "cc_cv": dict(steps="cc I=200 Vmin=1.2; cc I=-200 Vmax=1.75; cv V=1.75 Imin=50", end_on_cutoff=False),
    "cv_sub_steps": dict(steps="cc I=200 Vmin=1.2; cv V=1.9 Imin=5", end_on_cutoff=False, dt=600.0),
    # ends at a full host: the exit row is located at theta = 1 - 1e-3, where the voltage is determined (#14)
    "host_full": dict(R1_on=False, R2_on=False, steps="cc I=400 Vmin=0.2"),
    # adaptive time steps (#7): the same steps in every implementation
    "adaptive": dict(dt_mode="adaptive"),
    # a full host turns into ZMO (#5): host Mn as an unknown
    "zmc_transfer": dict(R1_on=False, R2_on=False, zhs="off", zmc_transfer=True, end_on_cutoff=False,
                         steps="cc I=400 Vmin=0.2; rest t=1800"),
    "adaptive_cc_cv": dict(steps="cc I=200 Vmin=1.2; cc I=-200 Vmax=1.75; cv V=1.75 Imin=50", end_on_cutoff=False,
                           dt_mode="adaptive"),
}
_PY = {}


def _python_table(name, tmp_path_factory):
    if name not in _PY:
        from znmno2_model.simulate import run
        r = run(Params(**{**FAST, **CASES[name]}))
        out = tmp_path_factory.mktemp("py") / f"{name}.txt"
        r.write(out)
        _PY[name] = (out, r.exit_reason)
    return _PY[name]


def _port_table(lang, name, tmp_path):
    out, inp = tmp_path / f"{name}_{lang}.txt", tmp_path / f"{name}_{lang}.nml"
    _input(inp, out, {**FAST, **CASES[name]})
    msg = _run(_program(lang), inp)
    return out, re.search(r"exit '(\w+)'", msg).group(1)


@pytest.mark.parametrize("name", sorted(CASES))
@pytest.mark.parametrize("lang", ["fortran", "cpp"])
def test_corrected_agrees_with_python(lang, name, tmp_path, tmp_path_factory):
    out, reason = _port_table(lang, name, tmp_path)
    ref, ref_reason = _python_table(name, tmp_path_factory)
    assert reason == ref_reason
    a_txt, b_txt = out.read_text().splitlines(), ref.read_text().splitlines()
    assert a_txt[0] == b_txt[0] and len(a_txt) == len(b_txt)
    a, b = np.loadtxt(out, skiprows=1, ndmin=2), np.loadtxt(ref, skiprows=1, ndmin=2)
    # the printed precision (8 digits) relative to each column's scale; near-zero columns at an absolute floor
    tol = 1e-6 * np.abs(b).max(axis=0) + 1e-15
    assert np.all(np.abs(a - b) <= tol), np.argwhere(np.abs(a - b) > tol)[:5]


@pytest.mark.parametrize("name", sorted(CASES))
def test_corrected_fortran_equals_cpp(name, tmp_path):
    f, _ = _port_table("fortran", name, tmp_path)
    c, _ = _port_table("cpp", name, tmp_path)
    fl, cl = f.read_text().splitlines(), c.read_text().splitlines()
    assert len(fl) == len(cl) and fl[0] == cl[0]
    if not EXACT:
        # Linux: the two compilers leave different round-off in quantities that cancel to zero (e.g. a ZHS
        # volume fraction of 1e-26 against 2e-17); everything else is identical
        a, b = np.loadtxt(f, skiprows=1, ndmin=2), np.loadtxt(c, skiprows=1, ndmin=2)
        assert np.all(np.abs(a - b) <= 1e-12 * np.abs(b).max(axis=0) + 1e-15)
        return
    for i, (x, y) in enumerate(zip(fl, cl)):
        cols = [k for k, (u, v) in enumerate(zip(x.split(), y.split())) if u != v]
        assert x == y, f"row {i}, columns {cols}:\nfortran {x}\nC++     {y}"


def test_corrected_with_a_phreeqc_database_and_log_k_overrides(tmp_path):
    """equilibria_db (tabs between fields, a redox species and a foreign element to leave out) and logk_file."""
    db = tmp_path / "mini.dat"
    db.write_text("SOLUTION_SPECIES\nH+ = H+\n\tlog_k\t0\ne- = e-\n\tlog_k\t0\nH2O = H2O\nZn+2 = Zn+2\n"
                  "Mn+2 = Mn+2\nSO4-2 = SO4-2\nH2O = OH- + H+\n\t-analytic\t293.29227\t0.1360833\t-10576.913"
                  "\t-123.73158\t0\t-6.996455e-5\n2 H2O = O2 + 4 H+ + 4 e-\n\tlog_k\t-86.08\n"
                  "SO4-2 + H+ = HSO4-\n\tlog_k\t1.988\nZn+2 + H2O = ZnOH+ + H+\n\tlog_k\t-8.96\n"
                  "Zn+2 + SO4-2 = ZnSO4\n\tlog_k\t2.37\nMn+2 + SO4-2 = MnSO4\n\tlog_k\t2.25\n"
                  "Mn+2 + Cl- = MnCl+\n\tlog_k\t0.61\nPHASES\n")
    lk = tmp_path / "logk.txt"
    lk.write_text("# overrides\nZnSO4 2.1\n")
    over = {**FAST, "equilibria_db": str(db), "logk_file": str(lk), "transport": "quasi"}
    from znmno2_model.simulate import run
    r = run(Params(**over))
    ref = tmp_path / "py.txt"
    r.write(ref)
    outs = []
    for lang in ("fortran", "cpp"):
        if not PROGRAMS[lang].exists():
            continue
        out, inp = tmp_path / f"{lang}.txt", tmp_path / f"{lang}.nml"
        _input(inp, out, over)
        _run(PROGRAMS[lang], inp)
        a, b = np.loadtxt(out, skiprows=1), np.loadtxt(ref, skiprows=1)
        assert a.shape == b.shape and np.all(np.abs(a - b) <= 1e-6 * np.abs(b).max(axis=0) + 1e-15)
        outs.append(out.read_bytes())
    if not outs:
        pytest.skip("no program built")
    assert all(o == outs[0] for o in outs)


# ---------------------------------------------------------------------- faithful ports
CHARGE = dict(rxnk_2="-8.5", rxnk_3="-7.5", frac_zmcx="0.4", frac_zmcmax="0.03", xmax_t="0.022",
              applied_current="0.000121", porosity="0.8", volfrac_mno2="0.07", stated_mass_loading="0.00121",
              zhs_ksp="30")
PHCELL = dict(rxnk_5="-9.0", fraction_kmno2="0.7")


def _faithful(lang, line, values, tmp_path):
    out, inp = tmp_path / f"{line}_{lang}.txt", tmp_path / f"{line}_{lang}.nml"
    _input(inp, out, {}, mode=f"faithful_{line}", faithful=values)
    _run(_program(lang), inp)
    return out.read_text().splitlines()


@pytest.mark.parametrize("line", ["charge", "phcell"])
def test_faithful_fortran_equals_cpp(line, tmp_path):
    values = CHARGE if line == "charge" else PHCELL
    assert _faithful("fortran", line, values, tmp_path) == _faithful("cpp", line, values, tmp_path)


# SHA-256 of the whole output of each line with the inputs above, on Linux x86-64 (GCC 14, as in CI), one for each C
# library whose exp and log round differently: Ubuntu 24.04's and Ubuntu 26.04's. Before recording a new value, run the
# tests with ZNMNO2_ORACLE: they compare the programs with the original programs' outputs.
FAITHFUL_SHA256 = {"charge": ("9c5c1bf9114732739f1064df3869a9eef2791b28b427ac814efb09692a3b58d1",
                              "9b966718f67df04040b8a7bee5ada6a9c7d3932b7803b56ff6255c221d6e5a57"),
                   "phcell": ("63d8354d2069b355274175b4d7ff2b65c63786e6dd23bc3ba14c274182614490",
                              "8e485875a791cc8fb26f363dbbd557d0f782612df18183e67cb979c3aae4c4be")}


@pytest.mark.skipif(platform.system() != "Linux" or platform.machine() != "x86_64", reason="recorded on Linux x86-64")
@pytest.mark.parametrize("line", ["charge", "phcell"])
@pytest.mark.parametrize("lang", ["fortran", "cpp"])
def test_faithful_output_is_unchanged(lang, line, tmp_path):
    """The public check of the byte-for-byte ports: a change of any output byte fails here."""
    rows = _faithful(lang, line, CHARGE if line == "charge" else PHCELL, tmp_path)
    digest = hashlib.sha256("\n".join(rows).encode()).hexdigest()
    assert digest in FAITHFUL_SHA256[line], f"{line} {lang}: {digest}, {len(rows)} lines, the last: {rows[-1]}"


@pytest.mark.parametrize("line", ["charge", "phcell"])
@pytest.mark.parametrize("lang", ["fortran", "cpp"])
def test_faithful_agrees_with_python(lang, line, tmp_path):
    """The first 1,100 steps (ramp and the first 100 s) against the Python faithful port, which uses the
    installed bandsolver (with fused multiply-adds it differs from the original in the last digits)."""
    from znmno2_model.faithful.charge import ChargeModel
    from znmno2_model.faithful.constants import Template
    from znmno2_model.faithful.phcell import PhCellModel, PhTemplate
    rows = _faithful(lang, line, CHARGE if line == "charge" else PHCELL, tmp_path)
    if line == "charge":
        m = ChargeModel(Template(**{k.upper() if k != "xmax_t" else "XMAX": v for k, v in CHARGE.items()}))
    else:
        m = PhCellModel(PhTemplate(**{k.upper(): v for k, v in PHCELL.items()}))
    assert m.run(max_steps=1100) == "max_steps"
    assert rows[0] == m.rows[0]
    num = lambda r: np.array([float(v) for i, v in enumerate(r.split()) if i != 4])
    for got, want in zip(rows[1:len(m.rows)], m.rows[1:]):
        a, b = num(got), num(want)
        assert np.allclose(a, b, rtol=1e-6, atol=1e-12), (got, want)


@pytest.mark.skipif(not ORACLE, reason="ZNMNO2_ORACLE not set (private reference outputs)")
@pytest.mark.parametrize("lang", ["fortran", "cpp"])
@pytest.mark.parametrize("line", ["charge", "phcell"])
def test_faithful_reproduces_the_original_programs(lang, line, tmp_path):
    """Every reference run, start to finish, byte for byte."""
    path = next((Path(ORACLE) / line).glob("simulation_params_*.txt"))
    for row in csv.DictReader(path.open()):
        k = row["Sim_label"]
        ref = Path(ORACLE) / "local" / line / k / "Time_Voltage.txt"
        if not ref.exists():
            continue
        vals = {("xmax_t" if c.strip("_") == "XMAX" else c.strip("_").lower()): v
                for c, v in row.items() if c.startswith("_")}
        rows = _faithful(lang, line, vals, tmp_path)
        assert rows == ref.read_text().splitlines(), f"{line} run {k}"


# ---------------------------------------------------------------------- documentation
def test_the_parameter_table_is_up_to_date():
    """docs/parameters.md is what scripts/param_table.py writes (read as UTF-8 on every system)."""
    spec = importlib.util.spec_from_file_location("param_table", ROOT / "scripts" / "param_table.py")
    script = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(script)
    assert script.table() == (ROOT / "docs" / "parameters.md").read_text(encoding="utf-8")


# ---------------------------------------------------------------------- bad input
BAD = [
    ("&options\n  ph_mode = 'speciatio'\n/\n", "ph_mode must be one of"),
    ("&cell\n  n_sep = 6, foo = 1.0\n/\n", ("foo", "&cell")),                        # unknown name
    ("&options\n  n_sep = 6\n/\n", ("n_sep", "&options")),                          # name in the wrong group
    ("&cellz\n  n_sep = 6\n/\n", "unknown namelist group &cellz"),
    ("&cell\n  n_sep = 6\n/\n&cell\n  n_cath = 8\n/\n", "namelist group &cell appears twice"),
    ("&protocol\n  steps = 'cx I=1'\n/\n", "unknown step type 'cx'"),
    ("&numerics\n  dt_mode = 'variable'\n/\n", "dt_mode must be one of"),
    ("&protocol\n  steps = 'cc I=1 I=2'\n/\n", "appears twice"),
    ("&protocol\n  steps = 'cv V=nan t=60'\n/\n", "bad number"),
    ("&protocol\n  steps = 'cc I=1x'\n/\n", "bad number"),
]
TYPING_MISTAKES = [
    ("&cell\n  n_cath = 40.9\n/\n", "integer"),                                         # was cut to 40
    ("&cell\n  L_cath = 0.01\n", "&cell has no closing /"),                              # kept the default
    ("&cell\n  L_cath = 0.01 0.02\n/\n", "&cell: expected name = value"),                # kept 0.01
    ("&cell\n  L_cath = , n_cath = 30\n/\n", "&cell: expected name = value"),
    ("&cell\n  L_cath = 0.01, L_CATH = 0.02\n/\n", "'l_cath' appears twice in &cell"),   # kept the last
    ("&cell\n  sigma = nan\n/\n", "'sigma' must be a finite number"),
    ("&cell\n  sigma = 1e999\n/\n", "'sigma' must be a finite number"),
    ("&options\n  ph_mode = fixed\n/\n", "fixed"),                                      # no quotes
    ("&options\n  R1_on = 'false'\n/\n", ""),                                           # switched R1 on in Python
    ("cell\n  n_cath = 30\n/\n", "text outside a namelist group"),                      # no &
]


@pytest.mark.parametrize("text,msg", BAD + TYPING_MISTAKES)
@pytest.mark.parametrize("lang", ["fortran", "cpp"])
def test_programs_reject_bad_input(lang, text, msg, tmp_path):
    """Each program stops with a non-zero exit and a message naming the problem (#10)."""
    nml = tmp_path / "bad.nml"
    nml.write_text(f"&run data_dir = '{DATA}' /\n" + text + "&output file = 'o.txt' /\n")
    r = subprocess.run([str(_program(lang)), str(nml)], cwd=tmp_path, capture_output=True, text=True)
    # a wrong type is found by the Fortran library, whose message names the group but not the type
    want = "&cell" if msg == "integer" and lang == "fortran" else msg
    msgs = want if isinstance(want, tuple) else (want,)
    assert r.returncode != 0 and all(m in r.stdout + r.stderr for m in msgs), r.stdout + r.stderr


@pytest.mark.parametrize("text,msg", TYPING_MISTAKES)
def test_python_rejects_typing_mistakes(text, msg, tmp_path):
    from znmno2_model.namelist import load
    nml = tmp_path / "bad.nml"
    nml.write_text(text + "&output file = 'o.txt' /\n")
    with pytest.raises(ValueError) as err:
        load(nml)
    assert msg in str(err.value)


@pytest.mark.parametrize("steps,msg", [("cc I=1 I=2", "appears twice"), ("cv V=nan t=60", "bad number"),
                                       ("cc I=1x", "bad number")])
def test_python_rejects_bad_protocols(steps, msg):
    from znmno2_model.simulate import run
    with pytest.raises(ValueError, match=msg):
        run(Params(steps=steps))


def test_python_rejects_a_repeated_group(tmp_path):
    from znmno2_model.namelist import load
    nml = tmp_path / "bad.nml"
    nml.write_text("&cell\n  n_sep = 6\n/\n&cell\n  n_cath = 8\n/\n")
    with pytest.raises(ValueError, match="namelist group &cell appears twice"):
        load(nml)


def test_input_builder_places_every_value(tmp_path):
    """Every value the port tests set reaches the input file (the builder refuses a name no group takes), and
    Python reads the file back to those values."""
    from znmno2_model.namelist import load
    over = {**FAST, **CASES["zmc_transfer"], "dt_mode": "adaptive", "rtol": 1e-5}
    nml = tmp_path / "in.nml"
    _input(nml, tmp_path / "o.txt", over)
    p, _ = load(nml)
    for k, v in over.items():
        assert getattr(p, k) == v, k
    with pytest.raises(KeyError):
        _input(nml, tmp_path / "o.txt", {"not_a_name": 1})


# values no run can use, as entries of the input file
IMPOSSIBLE = [
    ("cell", "n_cath = 0", "n_cath must be at least 1"),
    ("cell", "n_probe = 0", "n_probe must be at least 1"),
    ("cell", "L_cath = -0.02", "L_cath must be positive"),
    ("cell", "eps_cath = 0.99", "volume fractions of the solids exceed 1"),
    ("cell", "eps_sep = 1.5", "eps_sep must be above 0"),
    ("solids", "vf_ZMO = -0.01", "vf_ZMO must be 0 or more"),
    ("solids", "theta0 = 0", "theta0 must be between 0 and 1"),
    ("solids", "theta0 = 1", "theta0 must be between 0 and 1"),
    ("solids", "zmin = 0.6", "zmin must be below zmax"),
    ("electrolyte", "c_ZnSO4 = -1", "c_ZnSO4 must be 0 or more"),
    ("protocol", "V_min = 2.5", "V_min must be below V_max"),
    ("protocol", "cycles = 0", "cycles must be at least 1"),
    ("numerics", "dt = 0", "dt must be positive"),
    ("numerics", "rtol = 0, atol = 0", "rtol and atol must not both be 0"),
    ("numerics", "newton_max_iter = 0", "newton_max_iter must be at least 1"),
    ("numerics", "dt_min = 10, dt_max = 5", "dt_min must be at most dt_max"),
    ("output", "write_interval = 0", "write_interval must be positive"),
]


def _impossible_nml(group, entry, tmp_path):
    groups = {"run": [f"data_dir = '{DATA}'"], "output": ["file = 'o.txt'"]}
    groups.setdefault(group, []).append(entry)
    nml = tmp_path / "bad.nml"
    nml.write_text("".join(f"&{g}\n  " + ", ".join(e) + "\n/\n" for g, e in groups.items()))
    return nml


@pytest.mark.parametrize("group,entry,msg", IMPOSSIBLE)
def test_python_rejects_impossible_values(group, entry, msg, tmp_path):
    from znmno2_model.namelist import load
    with pytest.raises(ValueError, match=msg):
        load(_impossible_nml(group, entry, tmp_path))


@pytest.mark.parametrize("group,entry,msg", IMPOSSIBLE)
@pytest.mark.parametrize("lang", ["fortran", "cpp"])
def test_programs_reject_impossible_values(lang, group, entry, msg, tmp_path):
    """Each program stops before the run; most of these ran to meaningless results or failed later."""
    r = subprocess.run([str(_program(lang)), str(_impossible_nml(group, entry, tmp_path))], cwd=tmp_path,
                       capture_output=True, text=True, timeout=60)
    assert r.returncode != 0 and msg in r.stdout + r.stderr, r.stdout + r.stderr


def test_params_built_in_python_are_checked():
    with pytest.raises(ValueError, match="sigma must be finite"):
        Params(sigma=float("nan"))
    with pytest.raises(ValueError, match="cycles must be at least 1"):
        Params().with_(cycles=-3)


@pytest.mark.parametrize("text,missing", [("SOLUTION_SPECIES\nH2O = OH- + H+\n\tlog_k\t-14.0\n", "PHASES"),
                                          ("PHASES\n", "SOLUTION_SPECIES")])
@pytest.mark.parametrize("lang", ["fortran", "cpp"])
def test_programs_name_the_section_a_phreeqc_file_lacks(lang, text, missing, tmp_path):
    """Without SOLUTION_SPECIES they ran with no equilibria at all."""
    (tmp_path / "db.dat").write_text(text)
    inp = tmp_path / "in.nml"
    _input(inp, tmp_path / "out.txt", {**FAST, "equilibria_db": str(tmp_path / "db.dat")})
    r = subprocess.run([str(_program(lang)), str(inp)], capture_output=True, text=True, cwd=ROOT, timeout=60)
    assert r.returncode != 0 and f"has no {missing} section" in r.stdout + r.stderr, r.stdout + r.stderr


@pytest.mark.parametrize("lang", ["fortran", "cpp"])
def test_programs_warn_about_a_temperature_far_from_25_C(lang, tmp_path):
    inp = tmp_path / "in.nml"
    for T, warned in ((333.15, True), (296.0, False)):
        _input(inp, tmp_path / "out.txt", {**FAST, "T": T, "steps": "cc I=100 t=10"})
        r = subprocess.run([str(_program(lang)), str(inp)], capture_output=True, text=True, cwd=ROOT, timeout=60)
        assert r.returncode == 0 and ("equilibrium constants stay at 25 C" in r.stderr) == warned, r.stderr


STOPS = {  # case: (input file, message)
    "mode": ("&run mode = 'faithful' /\n", "mode must be corrected, faithful_charge or faithful_phcell"),
    "r3_ocp_spline": ("&run data_dir = 'no_r3' /\n", "r3_ocp_spline.txt"),
    "ph_spline": ("&run data_dir = 'no_ph' /\n&options ph_mode = 'spline' /\n", "ph_spline_phreeqc.txt"),
    "logk_file": (f"&run data_dir = '{DATA}' /\n&options logk_file = 'nowhere' /\n", "logk_file not found"),
    "equilibria_db": (f"&run data_dir = '{DATA}' /\n&options equilibria_db = 'nowhere' /\n", "equilibria_db not found"),
}


@pytest.mark.parametrize("case", STOPS)
@pytest.mark.parametrize("lang", ["fortran", "cpp"])
def test_programs_fail_on_a_wrong_mode_or_a_missing_file(lang, case, tmp_path):
    """The Fortran program stopped with the message but exit status 0, so a script took the run as good."""
    text, msg = STOPS[case]
    for folder, file in (("no_r3", "ph_spline_phreeqc.txt"), ("no_ph", "r3_ocp_spline.txt")):
        (tmp_path / folder).mkdir()
        shutil.copy(DATA / file, tmp_path / folder)
    (tmp_path / "in.nml").write_text(text)
    r = subprocess.run([str(_program(lang)), "in.nml"], cwd=tmp_path, capture_output=True, text=True, timeout=60)
    assert msg in r.stderr, r.stdout + r.stderr
    assert r.returncode != 0
