"""Switched (PWM) simulation of the buck converter.

The other scripts use the averaged model. This one switches the transistor at
the real frequency, with a freewheeling diode (discontinuous conduction is
allowed), so it shows the ripple and checks the cascaded PI with the PWM in
the loop.

1. Open loop at the three operating points of the design table: inductor
   current and output voltage ripple against the 5% and 1% limits.
2. Closed loop with the analytic gains of the worked example (L = 220 uH,
   C = 470 uF, R = 1 ohm, 20 kHz): 0 to 12 V reference step, then a load step
   from 1 ohm to 0.8 ohm.

Requires numpy and matplotlib. Usage: python switching_simulation.py
Writes the figures to ../images/.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

IMAGES = Path(__file__).resolve().parent.parent / "images"
VIN = 24.0
STEPS_PER_PERIOD = 400


def simulate(L, C, fsw, t_end, duty=None, ctrl=None, vref=None, r_load=None):
    """Integrate the switched buck with a fixed step.

    duty: fixed duty cycle (open loop), or None for closed loop.
    ctrl: dict with Kp_i, Ki_i, Kp_v, Ki_v (closed loop).
    vref, r_load: functions of time.
    """
    dt = 1.0 / (fsw * STEPS_PER_PERIOD)
    n = int(round(t_end / dt))
    t = np.arange(n) * dt
    iL = np.zeros(n)
    vo = np.zeros(n)
    d_hist = np.zeros(n)
    i, v = 0.0, 0.0
    int_v, int_i = 0.0, 0.0
    for k in range(n):
        tk = t[k]
        R = r_load(tk)
        if duty is None:
            ev = vref(tk) - v
            iref = ctrl["Kp_v"] * ev + ctrl["Ki_v"] * int_v
            ei = iref - i
            d_unsat = ctrl["Kp_i"] * ei + ctrl["Ki_i"] * int_i
            d = min(max(d_unsat, 0.0), 0.95)
            # anti-windup: integrate only while the duty cycle is not saturated
            if d == d_unsat:
                int_i += ei * dt
                int_v += ev * dt
        else:
            d = duty
        carrier = (tk * fsw) % 1.0
        on = carrier < d
        if on:
            di = (VIN - v) / L
        else:
            di = -v / L if i > 0 else 0.0
        i = max(i + di * dt, 0.0)
        v += (i - v / R) / C * dt
        iL[k], vo[k], d_hist[k] = i, v, d
    return t, iL, vo, d_hist


def open_loop_ripple():
    points = [  # P, Vo, D, fsw, L, C
        (12, 3.46, 0.144, 20e3, 820e-6, 220e-6),
        (60, 7.75, 0.323, 20e3, 682e-6, 220e-6),
        (120, 10.96, 0.456, 50e3, 220e-6, 71e-6),
    ]
    rows = []
    fig, axes = plt.subplots(2, 3, figsize=(13, 5.5), sharex="col")
    for col, (P, Vo, D, fsw, L, C) in enumerate(points):
        R = Vo ** 2 / P
        tau = max(L / R, R * C)
        t_end = 40 * tau + 200 / fsw
        t, iL, vo, _ = simulate(L, C, fsw, t_end, duty=D, r_load=lambda _t: R)
        last = t >= t_end - 5 / fsw
        di = np.ptp(iL[last]) / iL[last].mean() * 100
        dv = np.ptp(vo[last]) / vo[last].mean() * 100
        rows.append((P, vo[last].mean(), iL[last].mean(), di, dv))
        tw = (t[last] - t[last][0]) * 1e6
        axes[0, col].plot(tw, iL[last])
        axes[0, col].set_title(f"{P} W: D = {D}, {fsw / 1e3:.0f} kHz, L = {L * 1e6:.0f} uH")
        axes[0, col].set_ylabel("iL [A]")
        axes[1, col].plot(tw, vo[last], color="C1")
        axes[1, col].set_ylabel("vo [V]")
        axes[1, col].set_xlabel("time [us]")
        axes[0, col].text(0.02, 0.05, f"ripple {di:.1f}%", transform=axes[0, col].transAxes)
        axes[1, col].text(0.02, 0.05, f"ripple {dv:.2f}%", transform=axes[1, col].transAxes)
    for ax in axes.flat:
        ax.grid(alpha=0.3)
    fig.suptitle("Open loop, steady state (ideal switch and diode, no ESR)")
    fig.tight_layout()
    fig.savefig(IMAGES / "switching-ripple.png", dpi=110)
    plt.close(fig)
    return rows


def closed_loop():
    ctrl = {"Kp_i": 0.115, "Ki_i": 1445, "Kp_v": 1.18, "Ki_v": 2510}
    L, C, fsw = 220e-6, 470e-6, 20e3
    t_load = 6e-3
    t, iL, vo, d = simulate(
        L, C, fsw, 10e-3, ctrl=ctrl,
        vref=lambda tk: 12.0 if tk >= 1e-3 else 0.0,
        r_load=lambda tk: 0.8 if tk >= t_load else 1.0,
    )
    ms = t * 1e3
    # metrics of the reference step, from the average over each switching period
    per = STEPS_PER_PERIOD
    n_per = len(vo) // per
    vo_avg = vo[: n_per * per].reshape(n_per, per).mean(axis=1)
    t_avg = t[: n_per * per].reshape(n_per, per)[:, 0]
    step = (t_avg >= 1e-3) & (t_avg < t_load)
    overshoot = (vo_avg[step].max() - 12) / 12 * 100
    outside = np.where(np.abs(vo_avg[step] - 12) > 0.24)[0]
    settle = (t_avg[step][outside[-1]] - 1e-3) * 1e3 if len(outside) else 0.0
    load = t_avg >= t_load
    dip = 12 - vo_avg[load].min()
    out_l = np.where(np.abs(vo_avg[load] - 12) > 0.24)[0]
    rec = (t_avg[load][out_l[-1]] - t_load) * 1e3 if len(out_l) else 0.0

    fig, axes = plt.subplots(3, 1, figsize=(10, 7), sharex=True)
    axes[0].plot(ms, vo, lw=0.8, label="vo")
    axes[0].plot(ms, np.where(t >= 1e-3, 12.0, 0.0), "k--", lw=0.8, label="reference")
    axes[0].set_ylabel("vo [V]")
    axes[0].legend(loc="lower right")
    axes[1].plot(ms, iL, lw=0.6, color="C1")
    axes[1].set_ylabel("iL [A]")
    axes[2].plot(ms, d, lw=0.6, color="C2")
    axes[2].set_ylabel("duty cycle")
    axes[2].set_xlabel("time [ms]")
    axes[0].set_title("Closed loop, PWM at 20 kHz: 0 to 12 V step at 1 ms, load 1 to 0.8 ohm at 6 ms")
    for ax in axes:
        ax.grid(alpha=0.3)
        ax.axvline(t_load * 1e3, color="grey", lw=0.6, ls=":")
    fig.tight_layout()
    fig.savefig(IMAGES / "switching-closed-loop.png", dpi=110)
    plt.close(fig)
    return overshoot, settle, dip, rec


def main():
    IMAGES.mkdir(exist_ok=True)
    print("Open loop, steady state")
    for P, v, i, di, dv in open_loop_ripple():
        print(f"  {P:>3} W: vo = {v:.2f} V, iL = {i:.2f} A, "
              f"current ripple {di:.1f}%, voltage ripple {dv:.2f}%")
    os_, st, dip, rec = closed_loop()
    print("Closed loop, switched model")
    print(f"  reference step: overshoot {os_:.2f}%, 2% settling time {st:.2f} ms")
    print(f"  load step 1 to 0.8 ohm: dip {dip:.2f} V, back within 2% after {rec:.2f} ms")


if __name__ == "__main__":
    main()
