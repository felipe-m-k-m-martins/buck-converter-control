"""Builds the C cascaded PI of firmware/ with gcc and compares it with the Python simulation.

The switched simulation of analysis/digital_pi.py (step and load step of the
worked example) is run with the Python controller. The samples that the
controller received in each switching period and the duty cycle it computed
are written to a CSV file, which tests/test_pi_cascade.c replays through the
C controller. The C code is built twice: in double precision it must match
to 1e-9, in single precision (as on a microcontroller) to 1e-4.

Set REQUIRE_GCC=1 to fail instead of skipping when gcc is missing.
"""
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis"))

HAVE_GCC = shutil.which("gcc") is not None
needs_gcc = pytest.mark.skipif(not HAVE_GCC and os.environ.get("REQUIRE_GCC") != "1", reason="gcc not installed")


def build(tmp_path, precision):
    exe = tmp_path / f"test_pi_cascade_{precision}"
    cmd = ["gcc", "-std=c99", "-Wall", "-Wextra", "-Werror", "-O2", f"-DPI_REAL={precision}",
           "-I", str(ROOT / "firmware"), str(ROOT / "firmware" / "pi_cascade.c"),
           str(ROOT / "tests" / "test_pi_cascade.c"), "-lm", "-o", str(exe)]
    subprocess.run(cmd, check=True, capture_output=True, text=True)
    return exe


def write_trace(path, gains):
    """Run the Python digital controller and write what it saw and computed in each period."""
    import digital_pi as dp

    t, iL, vo, d = dp.simulate_digital(gains, dp.T_END, dp.vref_fn, dp.rload_fn)
    steps = dp.STEPS
    n_per = len(t) // steps
    with open(path, "w") as f:
        f.write("kp_i,ki_i,kp_v,ki_v,ts,d_min,d_max\n")
        f.write(",".join(repr(float(x)) for x in (gains["Kp_i"], gains["Ki_i"], gains["Kp_v"], gains["Ki_v"],
                                                  dp.T, 0.0, dp.D_MAX)) + "\n")
        f.write("vref,v,i,duty\n")
        for n in range(n_per - 1):
            k = n * steps
            # Samples are taken before the plant step k, so they are the values after step k - 1.
            v = vo[k - 1] if k > 0 else 0.0
            i = iL[k - 1] if k > 0 else 0.0
            # The duty computed in period n is applied in period n + 1.
            f.write(f"{dp.vref_fn(t[k])!r},{float(v)!r},{float(i)!r},{float(d[k + steps])!r}\n")
    return n_per - 1, d


@needs_gcc
def test_unit_checks(tmp_path):
    exe = build(tmp_path, "float")
    out = subprocess.run([str(exe)], capture_output=True, text=True)
    assert out.returncode == 0, out.stdout
    assert "all checks passed" in out.stdout


@needs_gcc
@pytest.mark.parametrize("case", ["DIGITAL", "ANALYTIC"])
@pytest.mark.parametrize("precision,tol", [("double", 1e-9), ("float", 1e-4)])
def test_matches_python(tmp_path, case, precision, tol):
    pytest.importorskip("control")
    import digital_pi as dp

    trace = tmp_path / f"trace_{case}.csv"
    periods, d = write_trace(trace, getattr(dp, case))
    if case == "ANALYTIC":
        # The unstable case spends a large part of the time at the limits, which exercises the anti-windup.
        assert np.mean((d <= 0.0) | (d >= dp.D_MAX)) > 0.2
    exe = build(tmp_path, precision)
    out = subprocess.run([str(exe), str(trace), str(tol)], capture_output=True, text=True)
    print(out.stdout)
    assert out.returncode == 0, out.stdout
    assert f"replay: {periods} periods" in out.stdout
