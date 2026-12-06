"""Analytic cascaded PI gains for each of the three operating points.

Simulation only, not tested on hardware. The README gives the gain rule and
one worked example (L = 220 uH, C = 470 uF, R = 1 ohm), which is not one of
the operating points of the design table. This script applies the same rule
to the 12, 60 and 120 W points (inductor, capacitor and switching frequency of
the design table, load R = Vo^2 / P, 24 V input):

- current loop on Vin / (L s): crossover fc_i = fsw / 10 (2 kHz at 20 kHz,
  5 kHz at 50 kHz), Kp_i = 2 pi fc_i L / Vin and the PI zero at fc_i,
  Ki_i = 2 pi fc_i Kp_i;
- voltage loop on 1 / (C s + 1/R): crossover fc_v = fc_i / 5,
  Kp_v = 2 pi fc_v C and the PI zero on the RC pole, Ki_v = Kp_v / (R C).

It also gives the gains of the rule used for the digital controller in
digital_pi.py (fc_i = fsw / 20, PI zero at fc_i / 4, same voltage loop rule)
and checks both sets:

1. phase margins of the continuous loops, as in verify_cascade.py;
2. phase margins of the sampled loops (zero-order hold, one period of delay,
   Tustin PIs), as in digital_pi.py;
3. a step of the reference from 0 to the output voltage of the point on the
   second order averaged model with the continuous PIs (linear, no PWM and no
   saturation): overshoot and 2% settling time.

The worked example is also computed, to check the rule against the gains
quoted in the README.

Requires numpy, matplotlib and control.
Usage: python gains_per_point.py   (writes ../images/gains-per-point.png)
"""
import csv
import warnings
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
IMAGES = ROOT / "images"
VIN = 24.0

# name, P [W], Vo [V], duty, fsw [Hz], L [H], C [F] (design table of the README)
POINTS = [
    ("12 W", 12.0, 3.46, 0.144, 20e3, 820e-6, 220e-6),
    ("60 W", 60.0, 7.75, 0.323, 20e3, 682e-6, 220e-6),
    ("120 W", 120.0, 10.96, 0.456, 50e3, 220e-6, 71e-6),
]
# worked example of the README: L, C, R, fsw, current loop crossover
EXAMPLE = {"name": "worked example", "L": 220e-6, "C": 470e-6, "R": 1.0, "fsw": 20e3, "fc_i": 2e3}

RULES = {
    "analytic": {"crossover_ratio": 10.0, "zero_ratio": 1.0},  # README rule
    "digital": {"crossover_ratio": 20.0, "zero_ratio": 4.0},   # rule of digital_pi.py
}


def gains(L, C, R, fc_i, zero_ratio=1.0):
    """PI gains from the README rule for a current loop crossover fc_i [Hz]."""
    kp_i = 2 * np.pi * fc_i * L / VIN
    ki_i = kp_i * 2 * np.pi * fc_i / zero_ratio
    fc_v = fc_i / 5
    kp_v = 2 * np.pi * fc_v * C
    ki_v = kp_v / (R * C)
    return {"Kp_i": kp_i, "Ki_i": ki_i, "Kp_v": kp_v, "Ki_v": ki_v, "fc_i": fc_i, "fc_v": fc_v}


def continuous_margins(g, L, C, R):
    """Phase margins [deg] and crossovers [Hz] of the continuous current and voltage loops."""
    import control as ct

    s = ct.tf([1, 0], [1])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _, pm_i, _, wc_i = ct.margin((g["Kp_i"] + g["Ki_i"] / s) * VIN / (L * s))
        _, pm_v, _, wc_v = ct.margin((g["Kp_v"] + g["Ki_v"] / s) / (C * s + 1 / R))
    return pm_i, wc_i / (2 * np.pi), pm_v, wc_v / (2 * np.pi)


def digital_margins(g, L, C, R, fsw):
    """Phase margins [deg] and crossovers [Hz] with sampling at fsw and one period of delay."""
    import control as ct

    T = 1.0 / fsw
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        z = ct.tf([1, 0], [1], T)
        ci = g["Kp_i"] + g["Ki_i"] * T / 2 * (z + 1) / (z - 1)
        cv = g["Kp_v"] + g["Ki_v"] * T / 2 * (z + 1) / (z - 1)
        g_int = ct.c2d(ct.tf([VIN / L], [1, 0]), T, "zoh")
        _, pm_i, _, wc_i = ct.margin(ci * g_int / z)
        a = np.array([[0, -1 / L], [1 / C, -1 / (R * C)]])
        b = np.array([[VIN / L], [0]])
        pd = ct.ss2tf(ct.c2d(ct.ss(a, b, np.eye(2), 0), T, "zoh"))
        g_id, g_vd = pd[0, 0], pd[1, 0]
        inner = ct.minreal(ci / z * g_vd / (1 + ci * g_id / z), verbose=False)
        stable_inner = bool(np.all(np.abs(ct.poles(ct.feedback(ci * g_int / z, 1))) < 1))
        _, pm_v, _, wc_v = ct.margin(cv * inner)
    if not stable_inner:
        pm_v, wc_v = np.nan, np.nan
    return pm_i, wc_i / (2 * np.pi), pm_v, wc_v / (2 * np.pi)


def step_response(g, L, C, R, vref, t_end=0.02, n=40001):
    """Reference step 0 to vref on the averaged model with the continuous cascade.

    Returns time, output voltage, inductor current and duty cycle (linear model, no limits).
    """
    import control as ct

    s = ct.tf("s")
    ci = ct.tf2ss(g["Kp_i"] + g["Ki_i"] / s, inputs="ei", outputs="d", name="Ci")
    cv = ct.tf2ss(g["Kp_v"] + g["Ki_v"] / s, inputs="ev", outputs="iref", name="Cv")
    a = np.array([[0, -1 / L], [1 / C, -1 / (R * C)]])
    b = np.array([[VIN / L], [0]])
    plant = ct.ss(a, b, np.eye(2), 0, inputs="d", outputs=["iL", "vo"], name="plant")
    sum_i = ct.summing_junction(inputs=["iref", "-iL"], output="ei", name="sum_i")
    sum_v = ct.summing_junction(inputs=["vref", "-vo"], output="ev", name="sum_v")
    loop = ct.interconnect([plant, ci, cv, sum_i, sum_v], inputs="vref", outputs=["vo", "iL", "d"])
    t = np.linspace(0, t_end, n)
    resp = ct.step_response(loop, T=t)
    vo = vref * np.asarray(np.squeeze(resp.outputs[0]), dtype=float)
    iL = vref * np.asarray(np.squeeze(resp.outputs[1]), dtype=float)
    d = vref * np.asarray(np.squeeze(resp.outputs[2]), dtype=float)
    return t, vo, iL, d


def step_metrics(t, vo, vref):
    overshoot = max((vo.max() - vref) / vref * 100, 0.0)
    outside = np.where(np.abs(vo - vref) > 0.02 * vref)[0]
    settling = t[outside[-1]] if len(outside) else 0.0
    return overshoot, settling


def design_point(name, L, C, R, fsw, vref, rule):
    fc_i = fsw / RULES[rule]["crossover_ratio"]
    g = gains(L, C, R, fc_i, RULES[rule]["zero_ratio"])
    pm_i, f_i, pm_v, f_v = continuous_margins(g, L, C, R)
    dpm_i, df_i, dpm_v, df_v = digital_margins(g, L, C, R, fsw)
    t, vo, iL, d = step_response(g, L, C, R, vref)
    overshoot, settling = step_metrics(t, vo, vref)
    return {"name": name, "rule": rule, "L": L, "C": C, "R": R, "fsw": fsw, "vref": vref, **g,
            "pm_i": pm_i, "f_i": f_i, "pm_v": pm_v, "f_v": f_v,
            "dpm_i": dpm_i, "df_i": df_i, "dpm_v": dpm_v, "df_v": df_v,
            "overshoot": overshoot, "settling": settling, "d_peak": float(d.max()), "d_min": float(d.min()),
            "iL_peak": float(iL.max()), "t": t, "vo": vo, "iL": iL, "d": d}


def run():
    rows = []
    for rule in RULES:
        for name, P, Vo, D, fsw, L, C in POINTS:
            R = Vo ** 2 / P
            rows.append(design_point(name, L, C, R, fsw, Vo, rule))
    ex = EXAMPLE
    example = design_point(ex["name"], ex["L"], ex["C"], ex["R"], ex["fsw"], 12.0, "analytic")
    return rows, example


def fmt_pm(pm, f):
    if not np.isfinite(pm):
        return "not defined (current loop unstable)"
    return f"{pm:.1f} deg at {f / 1e3:.2f} kHz"


def make_figure(rows, path):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    analytic = [r for r in rows if r["rule"] == "analytic"]
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.0), dpi=130)
    colors = ["#1f4e79", "#2e8b57", "#c0392b"]
    for r, c in zip(analytic, colors):
        ms = r["t"] * 1e3
        axes[0].plot(ms, r["vo"] / r["vref"], color=c, lw=1.3, label=f"{r['name']} ({r['vref']:.2f} V)")
        axes[1].plot(ms, r["iL"], color=c, lw=1.3, label=r["name"])
        axes[2].plot(ms, r["d"], color=c, lw=1.3, label=r["name"])
    axes[0].set_ylabel("vo / reference")
    axes[1].set_ylabel("Inductor current iL [A]")
    axes[2].axhline(0.95, color="#888888", lw=0.8, ls="--", label="duty limit of the controllers (0.95)")
    axes[2].set_ylabel("Duty cycle (no limit applied)")
    axes[0].set_title("Output voltage, 0 to Vo step", fontsize=9)
    axes[1].set_title("Inductor current", fontsize=9)
    axes[2].set_title("Duty cycle", fontsize=9)
    for a in axes:
        a.set_xlim(0, 6)
        a.set_xlabel("Time [ms]")
        a.legend(fontsize=7.5, frameon=False)
        a.tick_params(labelsize=8)
        for side in ("top", "right"):
            a.spines[side].set_visible(False)
    fig.suptitle("README gain rule at the three operating points, averaged model with continuous PIs "
                 "(simulation only)", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path)
    plt.close(fig)


def write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    keys = ["name", "rule", "L", "C", "R", "fsw", "fc_i", "fc_v", "Kp_i", "Ki_i", "Kp_v", "Ki_v",
            "pm_i", "f_i", "pm_v", "f_v", "dpm_i", "df_i", "dpm_v", "df_v", "overshoot", "settling", "d_min", "d_peak"]
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(keys)
        for r in rows:
            w.writerow([r[k] if isinstance(r[k], str) else f"{r[k]:.6g}" for k in keys])


def main(images=IMAGES):
    rows, example = run()
    print(f"Worked example (README rule): Kp_i {example['Kp_i']:.4f}, Ki_i {example['Ki_i']:.0f}, "
          f"Kp_v {example['Kp_v']:.3f}, Ki_v {example['Ki_v']:.0f}; "
          f"step {example['overshoot']:.2f}% overshoot, {example['settling'] * 1e3:.2f} ms")
    for rule in RULES:
        print(f"\n{rule} rule: current loop crossover fsw / {RULES[rule]['crossover_ratio']:g}, "
              f"PI zero at fc_i / {RULES[rule]['zero_ratio']:g}, voltage loop crossover fc_i / 5")
        for r in (r for r in rows if r["rule"] == rule):
            print(f"  {r['name']:6s} R {r['R']:.3f} ohm, fc_i {r['fc_i'] / 1e3:.1f} kHz, fc_v {r['fc_v']:.0f} Hz: "
                  f"Kp_i {r['Kp_i']:.4f}, Ki_i {r['Ki_i']:.1f}, Kp_v {r['Kp_v']:.4f}, Ki_v {r['Ki_v']:.1f}")
            print(f"         continuous: current {fmt_pm(r['pm_i'], r['f_i'])}, voltage {fmt_pm(r['pm_v'], r['f_v'])}; "
                  f"step {r['overshoot']:.2f}% overshoot, {r['settling'] * 1e3:.2f} ms, duty {r['d_min']:.3f} to {r['d_peak']:.3f}")
            print(f"         digital:    current {fmt_pm(r['dpm_i'], r['df_i'])}, "
                  f"voltage {fmt_pm(r['dpm_v'], r['df_v'])}")
    out = ROOT / "analysis" / "results" / "gains_per_point.csv"
    write_csv(out, rows)
    print(f"\nwrote {out.relative_to(ROOT)}")
    make_figure(rows, Path(images) / "gains-per-point.png")
    return rows, example


if __name__ == "__main__":
    main()
