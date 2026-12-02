"""Output voltage ripple of the switched buck with capacitor ESR.

Simulation only. switching_simulation.py uses an ideal capacitor. Here the
output capacitor has an equivalent series resistance (ESR), so the output
voltage is the capacitor voltage plus ESR times the capacitor current:

    vo = R / (R + ESR) * (vC + ESR * iL)

The converter is piecewise linear (switch on, switch off) in continuous
conduction, so the periodic steady state is found exactly with matrix
exponentials instead of integrating the start-up transient. The script checks
that the inductor current never reaches zero (continuous conduction).

Operating points from the design table of the README (24 V input, open loop
at the nominal duty cycle). The ESR values are a sweep, not the data of a
specific capacitor.

Usage: python esr_ripple.py [--no-figure]
Writes ../images/esr-ripple.png.
"""
import argparse
from pathlib import Path

import numpy as np
from scipy.linalg import expm, solve

IMAGES = Path(__file__).resolve().parent.parent / "images"
VIN = 24.0
SAMPLES_PER_PERIOD = 2000

# P [W], Vo [V], duty, fsw [Hz], L [H], C [F]
POINTS = [
    (12, 3.46, 0.144, 20e3, 820e-6, 220e-6),
    (60, 7.75, 0.323, 20e3, 682e-6, 220e-6),
    (120, 10.96, 0.456, 50e3, 220e-6, 71e-6),
]
ESR_SWEEP = [0.0, 0.010, 0.025, 0.050, 0.100, 0.200, 0.300]  # ohm
RIPPLE_LIMIT = 1.0  # % of the output voltage


def matrices(L, C, R, esr):
    """State x = [iL, vC]; returns A, B (input = switch state * VIN) and the output row."""
    k = R / (R + esr)
    A = np.array([
        [-k * esr / L, -k / L],
        [(1 - k * esr / R) / C, -k / (R * C)],
    ])
    B = np.array([VIN / L, 0.0])
    out = np.array([k * esr, k])
    return A, B, out


def phase_step(A, B, u, t):
    """Exact solution over time t: x(t) = Phi x(0) + Gamma, with constant input u."""
    n = A.shape[0]
    M = np.zeros((n + 1, n + 1))
    M[:n, :n] = A
    M[:n, n] = B * u
    E = expm(M * t)
    return E[:n, :n], E[:n, n]


def steady_state(L, C, R, esr, duty, fsw, samples=SAMPLES_PER_PERIOD):
    """Waveforms of iL, vC and vo over one switching period in steady state."""
    A, B, out = matrices(L, C, R, esr)
    T = 1.0 / fsw
    phi_on, g_on = phase_step(A, B, 1.0, duty * T)
    phi_off, g_off = phase_step(A, B, 0.0, (1 - duty) * T)
    # x0 = phi_off (phi_on x0 + g_on) + g_off
    x0 = solve(np.eye(2) - phi_off @ phi_on, phi_off @ g_on + g_off)

    dt = T / samples
    phi_dt_on, g_dt_on = phase_step(A, B, 1.0, dt)
    phi_dt_off, g_dt_off = phase_step(A, B, 0.0, dt)
    x = x0.copy()
    xs = np.zeros((samples + 1, 2))
    xs[0] = x
    n_on = int(round(duty * samples))
    for i in range(samples):
        if i < n_on:
            x = phi_dt_on @ x + g_dt_on
        else:
            x = phi_dt_off @ x + g_dt_off
        xs[i + 1] = x
    t = np.arange(samples + 1) * dt
    iL, vC = xs[:, 0], xs[:, 1]
    vo = xs @ out
    return t, iL, vC, vo


def ripple_table():
    rows = []
    for P, Vo, D, fsw, L, C in POINTS:
        R = Vo ** 2 / P
        for esr in ESR_SWEEP:
            _, iL, _, vo = steady_state(L, C, R, esr, D, fsw)
            if iL.min() <= 0:
                raise RuntimeError(f"discontinuous conduction at {P} W, ESR {esr} ohm")
            di = np.ptp(iL)
            rows.append({
                "P": P, "esr": esr, "vo": vo.mean(), "iL": iL.mean(),
                "di_pct": di / iL.mean() * 100,
                "dv_pct": np.ptp(vo) / vo.mean() * 100,
            })
    return rows


def esr_at_limit(P, Vo, D, fsw, L, C, limit=RIPPLE_LIMIT):
    """ESR [ohm] at which the output ripple reaches the limit (bisection)."""
    R = Vo ** 2 / P

    def ripple(esr):
        _, _, _, vo = steady_state(L, C, R, esr, D, fsw, samples=800)
        return np.ptp(vo) / vo.mean() * 100

    lo, hi = 0.0, 2.0
    if ripple(lo) >= limit:
        return 0.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if ripple(mid) < limit:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def make_figure(rows, limits, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    colors = ["#2f6db3", "#d9822b", "#3a9a5b"]
    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(12, 4.6), dpi=130)
    for (P, Vo, D, fsw, L, C), color, lim in zip(POINTS, colors, limits):
        sel = [r for r in rows if r["P"] == P]
        esr = np.array([r["esr"] for r in sel]) * 1e3
        dv = np.array([r["dv_pct"] for r in sel])
        ax0.plot(esr, dv, "-o", color=color, lw=2, ms=5,
                 label=f"{P} W ({C * 1e6:.0f} µF, {fsw / 1e3:.0f} kHz), limit at {lim * 1e3:.0f} mΩ")
    ax0.axhline(RIPPLE_LIMIT, color="#555555", lw=0.9, ls="--")
    ax0.text(5, RIPPLE_LIMIT * 1.02, "1% limit", fontsize=8, color="#555555", va="bottom")
    ax0.set_xlabel("Capacitor ESR [mΩ]")
    ax0.set_ylabel("Output voltage ripple, peak to peak [%]")
    ax0.set_title("Open loop, steady state", fontsize=10)
    ax0.legend(fontsize=8, frameon=False, loc="lower right")
    ax0.grid(color="#dddddd", lw=0.6)
    ax0.set_axisbelow(True)

    # Waveform of the 120 W point with and without ESR
    P, Vo, D, fsw, L, C = POINTS[2]
    R = Vo ** 2 / P
    for esr, color in ((0.0, "#9a9a9a"), (0.100, colors[2])):
        t, iL, vC, vo = steady_state(L, C, R, esr, D, fsw)
        ax1.plot(t * 1e6, vo, color=color, lw=2, label=f"ESR = {esr * 1e3:.0f} mΩ")
    ax1.set_xlabel("Time within one period [µs]")
    ax1.set_ylabel("Output voltage [V]")
    ax1.set_title("120 W point: with ESR the ripple follows the inductor current", fontsize=10)
    ax1.legend(fontsize=8, frameon=False)
    ax1.grid(color="#dddddd", lw=0.6)
    ax1.set_axisbelow(True)
    for ax in (ax0, ax1):
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description="Output ripple against capacitor ESR")
    parser.add_argument("--no-figure", action="store_true")
    args = parser.parse_args()

    rows = ripple_table()
    limits = [esr_at_limit(*p) for p in POINTS]

    print("Output voltage ripple (peak to peak, % of Vo), switched model with ESR")
    header = "ESR [mOhm] " + "".join(f"{p[0]:>9} W" for p in POINTS)
    print(header)
    for esr in ESR_SWEEP:
        vals = [r["dv_pct"] for r in rows if r["esr"] == esr]
        print(f"{esr * 1e3:10.0f} " + "".join(f"{v:10.2f}%" for v in vals))
    print("Inductor current ripple at ESR = 0: " + ", ".join(
        f"{r['P']} W {r['di_pct']:.1f}%" for r in rows if r["esr"] == 0.0))
    print("ESR at which the output ripple reaches 1%: " + ", ".join(
        f"{p[0]} W {lim * 1e3:.0f} mOhm" for p, lim in zip(POINTS, limits)))

    if not args.no_figure:
        IMAGES.mkdir(exist_ok=True)
        make_figure(rows, limits, IMAGES / "esr-ripple.png")


if __name__ == "__main__":
    main()
