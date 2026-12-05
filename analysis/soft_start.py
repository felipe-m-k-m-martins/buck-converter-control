"""Soft start (reference ramp) and current limit for the digital cascaded PI.

Simulation only, not tested on hardware. The controller is the digital PI of
digital_pi.py (Tustin, sampled once per switching period, duty cycle applied
in the next period, digital gains) on the switched converter of the worked
example: L = 220 uH, C = 470 uF, R = 1 ohm, 20 kHz, 24 V input.

Two additions to the controller:
- soft start: the voltage reference rises from 0 to 12 V along a linear ramp
  of length T_RAMP instead of a step;
- current limit: the current reference given by the voltage PI is clamped to
  I_MAX. While it is clamped, the voltage loop integrator is held
  (conditional integration, the same anti-windup rule as for the duty cycle
  limit), so the voltage loop does not wind up during an overload.

Test sequence: start at 1 ms, load 1 to 0.8 ohm at 20 ms (the load step of
digital_pi.py), overload to 0.25 ohm from 30 ms to 35 ms, then back to 1 ohm.
Four cases: step or ramp, with or without the current limit.

Requires numpy and matplotlib (and control for digital_pi.py).
Usage: python soft_start.py   (writes ../images/soft-start.png)
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import digital_pi as dp

IMAGES = Path(__file__).resolve().parent.parent / "images"

VIN, L, C, FSW, T = dp.VIN, dp.L, dp.C, dp.FSW, dp.T
STEPS = dp.STEPS
D_MAX = dp.D_MAX
GAINS = dp.DIGITAL
VREF = 12.0

T_START = 1e-3
T_RAMP = 5e-3
I_MAX = 18.0          # 1.5 times the 12 A of the nominal point (12 V on 1 ohm)
T_LOAD = 20e-3
T_OVER, T_OVER_END = 30e-3, 35e-3
R_OVER = 0.25
T_END = 45e-3


def vref_step(tk):
    return VREF if tk >= T_START else 0.0


def vref_ramp(tk, t_ramp=T_RAMP):
    if tk < T_START:
        return 0.0
    return VREF * min((tk - T_START) / t_ramp, 1.0)


def r_load(tk):
    if T_OVER <= tk < T_OVER_END:
        return R_OVER
    if T_LOAD <= tk < T_OVER:
        return 0.8
    return 1.0


def simulate(g, t_end, vref, rload, i_max=None):
    """Switched buck with the sampled cascaded PI, optional current reference limit.

    Same plant integration, PWM and sampling as digital_pi.simulate_digital.
    Returns time, iL, vo, duty, current reference and a flag per period that
    is 1 when the current reference was clamped.
    """
    dt = T / STEPS
    n = int(round(t_end / dt))
    t = np.arange(n) * dt
    iL = np.zeros(n)
    vo = np.zeros(n)
    d_hist = np.zeros(n)
    iref_hist = np.zeros(n)
    limited = np.zeros(n, dtype=bool)
    i, v = 0.0, 0.0
    int_i = int_v = 0.0
    ei_prev = ev_prev = 0.0
    d_now = d_next = 0.0
    iref = 0.0
    clamp = False
    for k in range(n):
        tk = t[k]
        if k % STEPS == 0:
            d_now = d_next
            ev = vref(tk) - v
            new_int_v = int_v + g["Ki_v"] * T / 2 * (ev + ev_prev)
            iref_unsat = g["Kp_v"] * ev + new_int_v
            iref = iref_unsat
            clamp = False
            if i_max is not None and iref_unsat > i_max:
                iref, clamp = i_max, True
            ei = iref - i
            new_int_i = int_i + g["Ki_i"] * T / 2 * (ei + ei_prev)
            d_unsat = g["Kp_i"] * ei + new_int_i
            d_next = min(max(d_unsat, 0.0), D_MAX)
            if d_next == d_unsat:
                int_i = new_int_i
                if not clamp:
                    int_v = new_int_v
            ei_prev, ev_prev = ei, ev
        frac = (tk * FSW) % 1.0
        carrier = abs(2.0 * frac - 1.0)
        if carrier < d_now:
            di = (VIN - v) / L
        else:
            di = -v / L if i > 0 else 0.0
        i = max(i + di * dt, 0.0)
        v += (i - v / rload(tk)) / C * dt
        iL[k], vo[k], d_hist[k], iref_hist[k], limited[k] = i, v, d_now, iref, clamp
    return t, iL, vo, d_hist, iref_hist, limited


def period_average(x):
    n_per = len(x) // STEPS
    return x[: n_per * STEPS].reshape(n_per, STEPS).mean(axis=1)


def settle_time(t_avg, vo_avg, t0, t1, target, band=0.02):
    """Time after t0 at which the period average enters and stays in the band around target."""
    win = (t_avg >= t0) & (t_avg < t1)
    out = np.where(np.abs(vo_avg[win] - target) > band * target)[0]
    return (t_avg[win][out[-1]] + T - t0) * 1e3 if len(out) else 0.0


def metrics(t, iL, vo, d, iref, limited):
    t_avg = t[: len(t) // STEPS * STEPS].reshape(-1, STEPS)[:, 0]
    vo_avg = period_average(vo)
    iL_avg = period_average(iL)
    start = (t >= T_START) & (t < T_LOAD)
    start_avg = (t_avg >= T_START) & (t_avg < T_LOAD)
    over_avg = (t_avg >= T_OVER_END - 2e-3) & (t_avg < T_OVER_END)
    after = (t_avg >= T_OVER_END) & (t_avg < T_END)
    return {
        "iL_peak_start": iL[start].max(),
        "iL_avg_peak_start": iL_avg[start_avg].max(),
        "overshoot": (vo_avg[start_avg].max() - VREF) / VREF * 100,
        "settle": settle_time(t_avg, vo_avg, T_START, T_LOAD, VREF),
        "limited_start_ms": limited[start].sum() * T / STEPS * 1e3,
        "iL_peak_over": iL[(t >= T_OVER) & (t < T_OVER_END)].max(),
        "iL_avg_over": iL_avg[over_avg].mean(),
        "vo_avg_over": vo_avg[over_avg].mean(),
        "recover": settle_time(t_avg, vo_avg, T_OVER_END, T_END, VREF),
        "overshoot_after": (vo_avg[after].max() - VREF) / VREF * 100,
        "duty_at_limit": np.mean((d[t >= T_START] <= 0.0) | (d[t >= T_START] >= D_MAX)) * 100,
    }


CASES = [
    ("step, no current limit", vref_step, None),
    (f"step, limit {I_MAX:g} A", vref_step, I_MAX),
    (f"{T_RAMP * 1e3:g} ms ramp, no current limit", vref_ramp, None),
    (f"{T_RAMP * 1e3:g} ms ramp, limit {I_MAX:g} A", vref_ramp, I_MAX),
]


def run_cases(t_end=T_END):
    out = []
    for name, vref, i_max in CASES:
        t, iL, vo, d, iref, lim = simulate(GAINS, t_end, vref, r_load, i_max)
        out.append({"name": name, "vref": vref, "i_max": i_max, "t": t, "iL": iL, "vo": vo, "d": d,
                    "iref": iref, "limited": lim, "metrics": metrics(t, iL, vo, d, iref, lim)})
    return out


def ramp_sweep(ramps_ms):
    """Peak inductor current and voltage overshoot at start up into 1 ohm against the ramp length.

    Run without the current limit: at start up the current stays below I_MAX
    in every case, so the limit does not change these values.
    """
    rows = []
    for r in ramps_ms:
        if r == 0:
            vref = vref_step
        else:
            def vref(tk, r=r):
                return vref_ramp(tk, r * 1e-3)
        t, iL, vo, d, iref, lim = simulate(GAINS, T_LOAD, vref, lambda tk: 1.0)
        t_avg = t[: len(t) // STEPS * STEPS].reshape(-1, STEPS)[:, 0]
        vo_avg = period_average(vo)
        overshoot = (vo_avg[t_avg >= T_START].max() - VREF) / VREF * 100
        settle = settle_time(t_avg, vo_avg, T_START, T_LOAD, VREF)
        rows.append([r, iL[t >= T_START].max(), overshoot, settle])
    return np.array(rows)


def make_figure(cases, sweep, path):
    colors = ["#c0392b", "#e59866", "#1f4e79", "#7fb3e0"]
    fig, axes = plt.subplots(2, 2, figsize=(13, 8.2))
    for c, col in zip(cases, colors):
        ms = c["t"] * 1e3
        axes[0, 0].plot(ms, c["vo"], lw=0.8, color=col, label=c["name"])
        axes[0, 1].plot(ms, c["iL"], lw=0.6, color=col, label=c["name"])
    for ax in axes[0]:
        for tx in (T_LOAD, T_OVER, T_OVER_END):
            ax.axvline(tx * 1e3, color="grey", lw=0.6, ls=":")
    axes[0, 0].set_ylabel("vo [V]")
    axes[0, 0].set_title("Output voltage: start at 1 ms, 0.8 ohm at 20 ms, 0.25 ohm from 30 to 35 ms", fontsize=10)
    axes[0, 1].axhline(I_MAX, color="k", lw=0.6, ls="--", label=f"current limit {I_MAX:g} A")
    axes[0, 1].set_ylabel("iL [A]")
    axes[0, 1].set_title("Inductor current", fontsize=10)
    for ax in axes[0]:
        ax.set_xlabel("time [ms]")
    axes[0, 0].legend(fontsize=8, loc="upper right")
    axes[0, 1].legend(fontsize=8, loc="upper left")

    ax = axes[1, 0]
    for c, col in zip(cases, colors):
        win = c["t"] < 12e-3
        ax.plot(c["t"][win] * 1e3, c["iL"][win], lw=0.7, color=col, label=c["name"])
    ax.axhline(I_MAX, color="k", lw=0.6, ls="--", label=f"current limit {I_MAX:g} A")
    ax.set_xlabel("time [ms]")
    ax.set_ylabel("iL [A]")
    ax.set_title("Inductor current at start up (the limit is not reached)", fontsize=10)
    ax.legend(fontsize=8, loc="upper right")

    ax = axes[1, 1]
    ax.plot(sweep[:, 0], sweep[:, 1], "o-", ms=3, color="#1f4e79", label="peak iL")
    ax.axhline(12.0, color="grey", lw=0.6, ls=":", label="steady state current, 12 A")
    ax.set_xlabel("reference ramp length [ms] (0 is a step)")
    ax.set_ylabel("peak inductor current at start up [A]", color="#1f4e79")
    ax2 = ax.twinx()
    ax2.plot(sweep[:, 0], sweep[:, 2], "s--", ms=3, color="#c0392b", label="voltage overshoot")
    ax2.set_ylabel("voltage overshoot [%]", color="#c0392b")
    ax2.set_ylim(0, None)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=8, loc="upper right")
    ax.set_title("Start up into 1 ohm against ramp length", fontsize=10)

    for a in axes.flat:
        a.grid(alpha=0.3)
    fig.suptitle("Soft start and current limit with the digital cascaded PI (20 kHz), simulation only", fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def main():
    IMAGES.mkdir(exist_ok=True)
    cases = run_cases()
    print(f"digital gains: Kp_i = {GAINS['Kp_i']:.4f}, Ki_i = {GAINS['Ki_i']:.1f}, "
          f"Kp_v = {GAINS['Kp_v']:.3f}, Ki_v = {GAINS['Ki_v']:.0f}")
    print("\nstart up into 1 ohm")
    print("case                           peak iL  peak avg iL  overshoot  settle  time limited")
    print("                                 [A]        [A]         [%]      [ms]      [ms]")
    for c in cases:
        m = c["metrics"]
        print(f"{c['name']:30s} {m['iL_peak_start']:7.2f} {m['iL_avg_peak_start']:10.2f} {m['overshoot']:10.2f}"
              f" {m['settle']:8.2f} {m['limited_start_ms']:9.2f}")
    print(f"\noverload {R_OVER} ohm from {T_OVER * 1e3:.0f} to {T_OVER_END * 1e3:.0f} ms, then 1 ohm")
    print("case                           peak iL  avg iL  avg vo  recover  overshoot after")
    print("                                 [A]      [A]     [V]     [ms]        [%]")
    for c in cases:
        m = c["metrics"]
        print(f"{c['name']:30s} {m['iL_peak_over']:7.2f} {m['iL_avg_over']:7.2f} {m['vo_avg_over']:7.2f}"
              f" {m['recover']:8.2f} {m['overshoot_after']:10.2f}")
    sweep = ramp_sweep([0, 1, 2, 3, 5, 8, 12])
    print("\nramp [ms]  peak iL [A]  overshoot [%]  settle [ms]")
    for row in sweep:
        print(f"{row[0]:8.0f} {row[1]:11.2f} {row[2]:13.2f} {row[3]:12.2f}")
    make_figure(cases, sweep, IMAGES / "soft-start.png")
    return cases, sweep


if __name__ == "__main__":
    main()
