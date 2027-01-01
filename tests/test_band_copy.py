"""The C++ program's embedded BAND solver is the bandsolver library's, number for number (see band_copy.cpp)."""
import os
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def test_embedded_solver_matches_bandsolver():
    cpp = Path(os.environ.get("ZNMNO2_CPP", ROOT / "build" / "cpp" / "znmno2_cpp"))
    if not cpp.exists():
        pytest.skip(f"{cpp} not built")
    exe = cpp.with_name("band_copy" + cpp.suffix)          # built with the C++ program
    r = subprocess.run([str(exe)], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
