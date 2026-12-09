"""Run the ngspice simulation of the voltage channel output stage and summarize it.

Simulation only, not tested on hardware. Runs voltage_channel.cir in a
temporary folder, reads the DC sweep, the step response and the frequency
response, compares them with the transfer function of
analysis/measurement_board.py and with the R8, C18 filter alone, prints a
summary and writes the figure.

Usage (from the repository root):

    python hardware/measurement-board/sim/run_voltage_channel.py
    python hardware/measurement-board/sim/run_voltage_channel.py --figure out.png
"""
import argparse
import math
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
NETLIST = HERE / "voltage_channel.cir"
sys.path.insert(0, str(ROOT / "analysis"))

import measurement_board as mb  # noqa: E402

T_STEP_UP = 100e-6
T_STEP_DOWN = 400e-6
V_STEP = 40.0
LSB = 3.3 / 4096          # 12-bit ADC with 3.3 V full scale, as in measurement_board.py
TAU = mb.R_OUT * mb.C_OUT


def read_table(path):
    with open(path) as f:
        names = f.readline().split()
    return names, np.loadtxt(path, skiprows=1)


def run_ngspice(workdir):
    if shutil.which("ngspice") is None:
        raise RuntimeError("ngspice not found")
    out = subprocess.run(["ngspice", "-b", str(NETLIST)], cwd=workdir, capture_output=True, text=True,
                         timeout=300)
    if out.returncode != 0:
        raise RuntimeError(out.stdout + out.stderr)
    measures = {}
    for line in out.stdout.splitlines():
        parts = line.split("=")
        if len(parts) == 2 and parts[0].strip() in ("v_hi", "t10", "t90", "g_dc", "f3db_out", "f3db_stage"):
            measures[parts[0].strip()] = float(parts[1].split()[0])
    _, dc = read_table(workdir / "dc.txt")
    _, tran = read_table(workdir / "tran.txt")
    _, ac = read_table(workdir / "ac.txt")
    return measures, dc, tran, ac


def settling_time(t, v, t0, t1, final, band):
    """Time after t0 until v stays within band of final, looking up to t1."""
    after = (t >= t0) & (t < t1)
    outside = np.where(after & (np.abs(v - final) > band))[0]
    if outside.size == 0:
        return 0.0
    return float(t[outside[-1] + 1] - t0)


def crossing(t, v, level, t0, rising=True):
    idx = np.where(t >= t0)[0]
    tt, vv = t[idx], v[idx]
    hit = np.where(vv >= level)[0] if rising else np.where(vv <= level)[0]
    k = hit[0]
    return float(tt[k - 1] + (level - vv[k - 1]) * (tt[k] - tt[k - 1]) / (vv[k] - vv[k - 1]))


def analyze(measures, dc, tran, ac):
    res = {}
    vin, vout = dc[:, 0], dc[:, 1]
    slope, offset = np.polyfit(vin, vout, 1)
    res["gain"], res["offset"] = float(slope), float(offset)
    res["gain_formula"], res["offset_formula"] = mb.gain_v, mb.offset_v
    res["dc_max_dev"] = float(np.max(np.abs(vout - (mb.gain_v * vin + mb.offset_v))))
    res["full_scale"] = float(vout[-1])

    t, vo, vout_t = tran[:, 0], tran[:, 2], tran[:, 3]
    res["v_low"], res["v_high"] = float(np.interp(T_STEP_UP - 1e-6, t, vout_t)), float(measures["v_hi"])
    lo, hi = res["v_low"], res["v_high"]
    span = hi - lo
    res["rise_10_90"] = crossing(t, vout_t, lo + 0.9 * span, T_STEP_UP) - crossing(t, vout_t, lo + 0.1 * span,
                                                                                   T_STEP_UP)
    res["fall_90_10"] = crossing(t, vout_t, lo + 0.1 * span, T_STEP_DOWN, rising=False) - crossing(
        t, vout_t, lo + 0.9 * span, T_STEP_DOWN, rising=False)
    res["settle_up_lsb"] = settling_time(t, vout_t, T_STEP_UP, T_STEP_DOWN, res["v_high"], LSB)
    res["settle_down_lsb"] = settling_time(t, vout_t, T_STEP_DOWN, t[-1] + 1.0, res["v_low"], LSB)
    win = (t > T_STEP_UP) & (t < T_STEP_UP + 20e-6)
    dvo = np.diff(vo[win]) / np.diff(t[win])
    res["opamp_max_slope"] = float(np.max(dvo))
    res["overshoot"] = float((np.max(vout_t[t > T_STEP_UP]) - hi) / span)
    res["rc_rise_10_90"] = TAU * math.log(9.0)
    res["rc_settle_lsb"] = TAU * math.log(span / LSB)

    res["f3db_out"], res["f3db_stage"] = measures["f3db_out"], measures["f3db_stage"]
    res["f3db_rc"] = mb.fc
    res["g_dc_db"] = measures["g_dc"]
    f, mag = ac[:, 0], ac[:, 1]
    res["att_at_fc"] = float(np.interp(math.log10(mb.fc), np.log10(f), mag) - mag[0])
    return res


def make_figure(path, dc, tran, ac, res):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(13, 4.2), dpi=130)
    ax = axes[0]
    t = tran[:, 0]
    sel = (t > 95e-6) & (t < 150e-6)
    ax.plot((t[sel] - T_STEP_UP) * 1e6, tran[sel, 2], color="#c0392b", lw=1.1, label="op amp output (U7)")
    ax.plot((t[sel] - T_STEP_UP) * 1e6, tran[sel, 3], color="#1f4e79", lw=1.5, label="V_out after R8, C18")
    tt = np.linspace(0, 50e-6, 300)
    span = res["v_high"] - res["v_low"]
    ax.plot(tt * 1e6, res["v_low"] + span * (1 - np.exp(-tt / TAU)), color="#888888", lw=0.9, ls="--",
            label="ideal RC, tau = 3.9 us")
    ax.set_xlabel("Time after the 0 to 40 V step [us]")
    ax.set_ylabel("Voltage [V]")
    ax.set_title(f"Step 0 to 40 V: rise 10 to 90% {res['rise_10_90'] * 1e6:.1f} us,\n"
                 f"within 1 LSB after {res['settle_up_lsb'] * 1e6:.1f} us", fontsize=9)
    ax.legend(fontsize=7.5, frameon=False, loc="lower right")

    ax = axes[1]
    ax.semilogx(ac[:, 0], ac[:, 1] - ac[0, 1], color="#1f4e79", lw=1.5, label="V_out")
    ax.semilogx(ac[:, 0], ac[:, 3] - ac[0, 3], color="#c0392b", lw=1.1, label="op amp output")
    ax.axhline(-3, color="#888888", lw=0.7, ls=":")
    ax.axvline(res["f3db_out"], color="#1f4e79", lw=0.7, ls=":")
    ax.set_xlim(100, 1e8)
    ax.set_ylim(-60, 5)
    ax.set_xlabel("Frequency [Hz]")
    ax.set_ylabel("Gain relative to DC [dB]")
    ax.set_title(f"Frequency response: -3 dB at {res['f3db_out'] / 1e3:.1f} kHz (V_out),\n"
                 f"{res['f3db_stage'] / 1e6:.2f} MHz (op amp stage)", fontsize=9)
    ax.legend(fontsize=7.5, frameon=False, loc="lower left")

    ax = axes[2]
    ax.plot(dc[:, 0], (dc[:, 1] - (mb.gain_v * dc[:, 0] + mb.offset_v)) * 1e6, color="#1f4e79", lw=1.2)
    ax.set_xlabel("Measured voltage [V]")
    ax.set_ylabel("V_out minus formula [uV]")
    ax.set_title(f"DC sweep: {res['gain']:.5f} V/V, {res['offset'] * 1e3:.2f} mV offset,\n"
                 f"40 V gives {res['full_scale']:.3f} V", fontsize=9)
    for a in axes:
        a.grid(color="#eeeeee", lw=0.6)
        for side in ("top", "right"):
            a.spines[side].set_visible(False)
    fig.suptitle("Voltage channel output stage in ngspice (simulation only, not tested on hardware)", fontsize=10)
    fig.tight_layout()
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path)
    plt.close(fig)


def simulate():
    with tempfile.TemporaryDirectory() as d:
        measures, dc, tran, ac = run_ngspice(Path(d))
    return analyze(measures, dc, tran, ac), dc, tran, ac


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--figure", default=str(ROOT / "images" / "voltage-channel-sim.png"))
    parser.add_argument("--no-figure", action="store_true")
    args = parser.parse_args()

    res, dc, tran, ac = simulate()
    print("DC sweep 0 to 40 V")
    print(f"  gain {res['gain']:.6f} V/V (formula {res['gain_formula']:.6f}), offset {res['offset'] * 1e3:.3f} mV "
          f"(formula {res['offset_formula'] * 1e3:.3f} mV), largest deviation {res['dc_max_dev'] * 1e6:.2f} uV")
    print(f"  40 V gives {res['full_scale']:.4f} V")
    print("Step 0 to 40 V and back")
    print(f"  levels {res['v_low'] * 1e3:.2f} mV and {res['v_high']:.4f} V, overshoot {res['overshoot'] * 100:.3f}%")
    print(f"  rise 10 to 90%: {res['rise_10_90'] * 1e6:.2f} us (RC alone {res['rc_rise_10_90'] * 1e6:.2f} us), "
          f"fall 90 to 10%: {res['fall_90_10'] * 1e6:.2f} us")
    print(f"  within 1 LSB ({LSB * 1e3:.3f} mV): {res['settle_up_lsb'] * 1e6:.1f} us up, "
          f"{res['settle_down_lsb'] * 1e6:.1f} us down (RC alone {res['rc_settle_lsb'] * 1e6:.1f} us)")
    print(f"  largest slope of the op amp output: {res['opamp_max_slope'] / 1e6:.2f} V/us")
    print("Frequency response")
    print(f"  DC gain {res['g_dc_db']:.2f} dB, -3 dB at {res['f3db_out'] / 1e3:.2f} kHz "
          f"(RC alone {res['f3db_rc'] / 1e3:.2f} kHz), op amp stage {res['f3db_stage'] / 1e6:.3f} MHz")
    print(f"  attenuation at {res['f3db_rc'] / 1e3:.1f} kHz: {res['att_at_fc']:.2f} dB")
    if not args.no_figure:
        make_figure(args.figure, dc, tran, ac, res)


if __name__ == "__main__":
    main()
