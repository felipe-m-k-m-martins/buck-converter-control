"""Battery voltage drop from 24 to 21 V and load steps at the three operating points.

Simulation only, not tested on hardware. The controller is the digital
cascaded PI of digital_pi.py (Tustin, sampled once per switching period at the
start of a center-aligned PWM period, duty cycle applied in the next period,
duty cycle limited to 0 to 0.95 with conditional integration) with the gains
of the digital rule of gains_per_point.py (fc_i = fsw / 20, PI zero at
fc_i / 4, fc_v = fc_i / 5, zero on the RC pole), designed for a 24 V input.
The plant is the switched buck of each operating point of the design table
(inductor, capacitor, switching frequency, load R = Vo^2 / P).

Test sequence at each point, starting from steady state at 24 V:
- at 5 ms the battery voltage drops from 24 V to 21 V in one step (the worst
  case of a sag; a real battery sags more slowly);
- at 15 ms the load steps from R to 0.8 R (25% more power), still at 21 V;
- at 25 ms the load goes back to R;
- the same two load steps are also run at 24 V to compare.

The loop gain of the current loop is proportional to the input voltage
(plant Vin / (L s)), so the phase margins of the sampled loops are also
computed at 21 V.

Requires numpy, matplotlib and control.
Usage: python battery_sag.py   (writes ../images/battery-sag.png and
../analysis/results/battery_sag.csv)
"""
import csv
import warnings
from pathlib import Path

import numpy as np

import gains_per_point as gp

ROOT = Path(__file__).resolve().parent.parent
IMAGES = ROOT / "images"
RESULTS = ROOT / "analysis" / "results"

VIN_NOMINAL = 24.0
VIN_LOW = 21.0
D_MAX = 0.95
STEPS = 400                 # integration steps per switching period
T_SAG = 5e-3
T_LOAD_UP, T_LOAD_DOWN = 15e-3, 25e-3
T_END = 35e-3
LOAD_FACTOR = 0.8
BAND = 0.02                 # settling band, fraction of Vo


def point_gains(fsw, L, C, R):
    rule = gp.RULES["digital"]
    return gp.gains(L, C, R, fsw / rule["crossover_ratio"], rule["zero_ratio"])


def sampled_margins(g, L, C, R, fsw, vin):
    """Phase margins [deg] of the sampled current and voltage loops for an input voltage vin."""
    import control as ct

    T = 1.0 / fsw
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        z = ct.tf([1, 0], [1], T)
        ci = g["Kp_i"] + g["Ki_i"] * T / 2 * (z + 1) / (z - 1)
        cv = g["Kp_v"] + g["Ki_v"] * T / 2 * (z + 1) / (z - 1)
        g_int = ct.c2d(ct.tf([vin / L], [1, 0]), T, "zoh")
        _, pm_i, _, wc_i = ct.margin(ci * g_int / z)
        a = np.array([[0, -1 / L], [1 / C, -1 / (R * C)]])
        b = np.array([[vin / L], [0]])
        pd = ct.ss2tf(ct.c2d(ct.ss(a, b, np.eye(2), 0), T, "zoh"))
        g_id, g_vd = pd[0, 0], pd[1, 0]
        inner = ct.minreal(ci / z * g_vd / (1 + ci * g_id / z), verbose=False)
        _, pm_v, _, wc_v = ct.margin(cv * inner)
    return pm_i, wc_i / (2 * np.pi), pm_v, wc_v / (2 * np.pi)


def simulate(g, L, C, fsw, vref, vin_fn, r_fn, t_end=T_END):
    """Switched buck with the sampled cascaded PI, started from steady state.

    vin_fn and r_fn are functions of time. Returns time, iL, vo, duty and vin.
    """
    T = 1.0 / fsw
    dt = T / STEPS
    n = int(round(t_end / dt))
    t = np.arange(n) * dt
    iL = np.zeros(n)
    vo = np.zeros(n)
    d_hist = np.zeros(n)
    vin_hist = np.zeros(n)
    r0 = r_fn(0.0)
    vin0 = vin_fn(0.0)
    # steady state: output at the reference, integrators holding the load current and the duty cycle
    v = vref
    i = vref / r0
    int_v = vref / r0
    int_i = vref / vin0
    ei_prev = ev_prev = 0.0
    d_now = d_next = vref / vin0
    for k in range(n):
        tk = t[k]
        if k % STEPS == 0:
            d_now = d_next
            ev = vref - v
            new_int_v = int_v + g["Ki_v"] * T / 2 * (ev + ev_prev)
            iref = g["Kp_v"] * ev + new_int_v
            ei = iref - i
            new_int_i = int_i + g["Ki_i"] * T / 2 * (ei + ei_prev)
            d_unsat = g["Kp_i"] * ei + new_int_i
            d_next = min(max(d_unsat, 0.0), D_MAX)
            if d_next == d_unsat:
                int_i, int_v = new_int_i, new_int_v
            ei_prev, ev_prev = ei, ev
        frac = (tk * fsw) % 1.0
        carrier = abs(2.0 * frac - 1.0)
        vin = vin_fn(tk)
        if carrier < d_now:
            di = (vin - v) / L
        else:
            di = -v / L if i > 0 else 0.0
        i = max(i + di * dt, 0.0)
        v += (i - v / r_fn(tk)) / C * dt
        iL[k], vo[k], d_hist[k], vin_hist[k] = i, v, d_now, vin
    return t, iL, vo, d_hist, vin_hist


def period_average(x):
    n_per = len(x) // STEPS
    return x[: n_per * STEPS].reshape(n_per, STEPS).mean(axis=1)


def event_metrics(t_avg, vo_avg, t0, t1, vref):
    """Largest deviation of the period average from vref after t0 [V] and time to stay in the 2% band [ms]."""
    period = t_avg[1] - t_avg[0]
    # half a period of margin so that rounding of the period start times does not move a period across t0 or t1
    win = (t_avg >= t0 - period / 2) & (t_avg < t1 - period / 2)
    dev = vo_avg[win] - vref
    worst = dev[np.argmax(np.abs(dev))]
    out = np.where(np.abs(dev) > BAND * vref)[0]
    settle = (t_avg[win][out[-1]] + period - t0) * 1e3 if len(out) else 0.0
    return float(worst), float(settle)


def ripple(t, iL, vo, t0, t1):
    """Peak to peak ripple of iL and vo in % of their average over a window of steady state."""
    win = (t >= t0) & (t < t1)
    return (float(np.ptp(iL[win]) / iL[win].mean() * 100), float(np.ptp(vo[win]) / vo[win].mean() * 100))


def run_point(name, P, Vo, fsw, L, C):
    R = Vo ** 2 / P
    g = point_gains(fsw, L, C, R)

    def vin_sag(tk):
        return VIN_LOW if tk >= T_SAG else VIN_NOMINAL

    def vin_flat(tk):
        return VIN_NOMINAL

    def r_fn(tk):
        return R * LOAD_FACTOR if T_LOAD_UP <= tk < T_LOAD_DOWN else R

    out = {"name": name, "P": P, "Vo": Vo, "fsw": fsw, "L": L, "C": C, "R": R, "gains": g,
           "margins_24": sampled_margins(g, L, C, R, fsw, VIN_NOMINAL),
           "margins_21": sampled_margins(g, L, C, R, fsw, VIN_LOW)}
    for key, vin_fn in (("sag", vin_sag), ("flat", vin_flat)):
        t, iL, vo, d, vin = simulate(g, L, C, fsw, Vo, vin_fn, r_fn)
        t_avg = t[: len(t) // STEPS * STEPS].reshape(-1, STEPS)[:, 0]
        vo_avg = period_average(vo)
        d_avg = period_average(d)
        res = {"t": t, "iL": iL, "vo": vo, "d": d, "vin": vin, "t_avg": t_avg, "vo_avg": vo_avg}
        if key == "sag":
            res["sag"] = event_metrics(t_avg, vo_avg, T_SAG, T_LOAD_UP, Vo)
        res["up"] = event_metrics(t_avg, vo_avg, T_LOAD_UP, T_LOAD_DOWN, Vo)
        res["down"] = event_metrics(t_avg, vo_avg, T_LOAD_DOWN, T_END, Vo)
        before = (t_avg >= T_SAG - 1e-3) & (t_avg < T_SAG)
        after = (t_avg >= T_LOAD_UP - 1e-3) & (t_avg < T_LOAD_UP)
        res["duty_before"] = float(d_avg[before].mean())
        res["duty_after"] = float(d_avg[after].mean())
        res["duty_max"] = float(d.max())
        res["duty_min"] = float(d[t >= T_SAG].min())
        res["at_limit"] = bool(np.any((d >= D_MAX) | (d <= 0.0)))
        res["ripple_before"] = ripple(t, iL, vo, T_SAG - 1e-3, T_SAG)
        res["ripple_after"] = ripple(t, iL, vo, T_LOAD_UP - 1e-3, T_LOAD_UP)
        res["vo_error_after"] = float(vo[(t >= T_LOAD_UP - 1e-3) & (t < T_LOAD_UP)].mean() - Vo)
        out[key] = res
    return out


def run():
    return [run_point(name, P, Vo, fsw, L, C) for name, P, Vo, _, fsw, L, C in gp.POINTS]


def make_figure(rows, path):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(3, 3, figsize=(13, 8.6), dpi=120, sharex=True)
    for col, r in enumerate(rows):
        s, f = r["sag"], r["flat"]
        ms = s["t_avg"] * 1e3
        ax = axes[0, col]
        ax.plot(s["t"] * 1e3, s["vo"], color="#7fb3e0", lw=0.5, label="vo, 24 to 21 V at 5 ms")
        ax.plot(ms, s["vo_avg"], color="#1f4e79", lw=1.2, label="period average, with the sag")
        ax.plot(f["t_avg"] * 1e3, f["vo_avg"], color="#e59866", lw=1.0, ls="--", label="period average, 24 V")
        ax.axhspan(r["Vo"] * (1 - BAND), r["Vo"] * (1 + BAND), color="#cccccc", alpha=0.4, lw=0,
                   label="2% band")
        ax.set_title(f"{r['name']}: Vo = {r['Vo']:.2f} V, R = {r['R']:.3f} ohm, {r['fsw'] / 1e3:.0f} kHz",
                     fontsize=9)
        ax = axes[1, col]
        ax.plot(s["t"] * 1e3, s["iL"], color="#2e8b57", lw=0.5)
        ax = axes[2, col]
        ax.plot(s["t"] * 1e3, s["d"], color="#1f4e79", lw=0.8, label="with the sag")
        ax.plot(f["t"] * 1e3, f["d"], color="#e59866", lw=0.8, ls="--", label="24 V")
        ax.set_xlabel("time [ms]")
    axes[0, 0].set_ylabel("vo [V]")
    axes[1, 0].set_ylabel("iL [A] (with the sag)")
    axes[2, 0].set_ylabel("duty cycle")
    axes[0, 0].legend(fontsize=7, loc="lower left", frameon=False)
    axes[2, 0].legend(fontsize=7, loc="upper left", frameon=False)
    for ax in axes.flat:
        for tx in (T_SAG, T_LOAD_UP, T_LOAD_DOWN):
            ax.axvline(tx * 1e3, color="grey", lw=0.6, ls=":")
        ax.tick_params(labelsize=8)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    fig.suptitle("Battery 24 to 21 V at 5 ms, load R to 0.8 R at 15 ms and back at 25 ms, "
                 "digital cascaded PI with the gains of each point (simulation only)", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path)
    plt.close(fig)


def write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["point", "vin_case", "event", "worst_deviation_V", "worst_deviation_pct", "settle_ms"])
        for r in rows:
            for key in ("sag", "flat"):
                res = r[key]
                for ev in ("sag", "up", "down"):
                    if ev not in res:
                        continue
                    dev, st = res[ev]
                    w.writerow([r["name"], "24 to 21 V" if key == "sag" else "24 V", ev,
                                f"{dev:.4f}", f"{dev / r['Vo'] * 100:.3f}", f"{st:.3f}"])


def main(images=IMAGES, results=RESULTS):
    rows = run()
    for r in rows:
        g = r["gains"]
        s, f = r["sag"], r["flat"]
        pm24, pm21 = r["margins_24"], r["margins_21"]
        print(f"{r['name']}: R {r['R']:.3f} ohm, Kp_i {g['Kp_i']:.4f}, Ki_i {g['Ki_i']:.1f}, "
              f"Kp_v {g['Kp_v']:.4f}, Ki_v {g['Ki_v']:.1f}")
        print(f"  sampled margins: current {pm24[0]:.1f} deg at {pm24[1]:.0f} Hz (24 V), "
              f"{pm21[0]:.1f} deg at {pm21[1]:.0f} Hz (21 V); voltage {pm24[2]:.1f} deg (24 V), {pm21[2]:.1f} deg (21 V)")
        dev, st = s["sag"]
        print(f"  24 to 21 V step: worst deviation {dev * 1e3:+.1f} mV ({dev / r['Vo'] * 100:+.2f}%), "
              f"outside 2% for {st:.2f} ms; duty {s['duty_before']:.4f} to {s['duty_after']:.4f}")
        for key, label in (("flat", "24 V"), ("sag", "21 V")):
            res = r[key]
            (du, su), (dd, sd) = res["up"], res["down"]
            print(f"  load steps at {label}: R to 0.8 R {du * 1e3:+.0f} mV ({du / r['Vo'] * 100:+.2f}%), {su:.2f} ms; "
                  f"back to R {dd * 1e3:+.0f} mV ({dd / r['Vo'] * 100:+.2f}%), {sd:.2f} ms; "
                  f"duty {res['duty_min']:.3f} to {res['duty_max']:.3f}, at a limit: {res['at_limit']}")
        print(f"  ripple iL, vo: {s['ripple_before'][0]:.2f}%, {s['ripple_before'][1]:.3f}% at 24 V; "
              f"{s['ripple_after'][0]:.2f}%, {s['ripple_after'][1]:.3f}% at 21 V; "
              f"vo average error at 21 V {s['vo_error_after'] * 1e3:+.1f} mV")
    out = Path(results) / "battery_sag.csv"
    write_csv(out, rows)
    print(f"\nwrote {out}")
    make_figure(rows, Path(images) / "battery-sag.png")
    return rows


if __name__ == "__main__":
    main()
