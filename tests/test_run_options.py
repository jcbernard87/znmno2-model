"""Options of a run, and where its files go."""
from pathlib import Path

import numpy as np

from znmno2_model.params import Params
from znmno2_model.simulate import run

ROOT = Path(__file__).resolve().parents[1]


def _check_last_row(run, dt, write_interval):
    """run(max_steps) ends with a row of its last state, and writes no row twice."""
    for n in (0, 5, int(write_interval / dt), int(write_interval / dt) + 1):
        r = run(n)
        times = r.array[:, 0]
        assert r.exit_reason == "max_steps" and r.steps == n
        assert abs(times[-1] * 3600.0 - n * dt) < 1e-6, (n, times)
        assert (np.diff(times) > 0).all(), (n, times)


def test_a_run_stopped_by_max_steps_writes_its_last_state():
    p = Params(n_probe=4, n_sep=6, n_cath=8, dt=5.0, write_interval=20.0)
    _check_last_row(lambda n: run(p, max_steps=n), p.dt, p.write_interval)


def test_the_default_input_is_part_of_the_package(tmp_path, monkeypatch):
    """Without an argument the command must also work from an installed wheel, which has no input/ folder."""
    from znmno2_model import __main__ as cli
    package = Path(cli.__file__).parent
    assert cli.DEFAULT_INPUT.parent == package
    assert cli.DEFAULT_INPUT.read_text(encoding="utf-8") == (ROOT / "input" / "default.nml").read_text(encoding="utf-8")
    assert "default.nml" in (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(cli, "run", lambda p: run(p, max_steps=3))
    assert cli.main([]) == 0
    assert [f.name for f in tmp_path.iterdir()] == ["znmno2_out.txt"]
