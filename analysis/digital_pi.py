"""Digital cascaded PI: Tustin discretization, sampling at the switching frequency and one period of delay.

Simulation only, not tested on hardware. The other scripts run the PI in
continuous time, so the inductor current ripple reaches the duty cycle
through the proportional gain of the current loop. A microcontroller samples
the current and the voltage once per switching period and applies the new
duty cycle in the next period. This script models that controller on the
switched converter of switching_simulation.py and compares it with the
continuous one.

Controller model:
- PI discretized with the Tustin (bilinear) rule, period T = 1 / fsw;
- center-aligned PWM (triangular carrier): the on time is centered in the
  period and iL and vo are sampled at the start of each period, in the
  middle of the off time, where the inductor current crosses its average;
- the duty cycle computed from the samples of period n is applied in
  period n + 1 (one period of computation delay);
- same saturation (0 to 0.95) and anti-windup as the continuous controller.

1. Linear analysis on the averaged model, discretized with zero-order hold:
   phase margins of the continuous and digital loops.
2. Switched simulation, worked example (L = 220 uH, C = 470 uF, R = 1 ohm,
   20 kHz): 0 to 12 V reference step at 1 ms, load 1 to 0.8 ohm at 20 ms.

Requires numpy, matplotlib and control.
Usage: python digital_pi.py   (writes ../images/digital-pi.png)
"""
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import switching_simulation as sw

IMAGES = Path(__file__).resolve().parent.parent / "images"

VIN, L, C, R = sw.VIN, 220e-6, 470e-6, 1.0
FSW = 20e3
T = 1.0 / FSW
D_MAX = 0.95
STEPS = sw.STEPS_PER_PERIOD

# Analytic gains of the worked example in the README (current loop crossover
# near 2 kHz, PI zero at the crossover; voltage loop five times slower with
# its zero on the RC pole).
ANALYTIC = {"Kp_i": 0.115, "Ki_i": 1445, "Kp_v": 1.18, "Ki_v": 2510}


def rule_gains(fc_i, zero_ratio=1.0):
    """Gains from the README rule for a current loop crossover fc_i [Hz].

    Kp_i = 2 pi fc_i L / Vin, PI zero at fc_i / zero_ratio; voltage loop
    crossover fc_i / 5 with Kp_v = 2 pi fc_v C and its zero on the RC pole.
    zero_ratio = 1 gives the analytic gains of the README.
    """
    kp_i = 2 * np.pi * fc_i * L / VIN
    ki_i = kp_i * 2 * np.pi * fc_i / zero_ratio
    kp_v = 2 * np.pi * (fc_i / 5) * C
    ki_v = kp_v / (R * C)
    return {"Kp_i": kp_i, "Ki_i": ki_i, "Kp_v": kp_v, "Ki_v": ki_v}


# Gains for the digital controller: same rule, current loop crossover lowered
# to 1 kHz (fsw / 20) and PI zero placed at fc_i / 4.
DIGITAL = rule_gains(1000.0, zero_ratio=4.0)


def loop_margins(g, digital):
    """Phase margins [deg] and crossovers [Hz] of the current and voltage loops.

    Continuous: current loop on Vin / (L s), voltage loop on 1 / (C s + 1/R),
    as in verify_cascade.py. Digital: the second-order averaged plant
    discretized with zero-order hold at T, one period of delay z^-1 and
    Tustin PIs; the voltage loop is broken with the digital current loop
    closed.
    """
    import control as ct

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if not digital:
            s = ct.tf([1, 0], [1])
            _, pm_i, _, wc_i = ct.margin((g["Kp_i"] + g["Ki_i"] / s) * VIN / (L * s))
            _, pm_v, _, wc_v = ct.margin((g["Kp_v"] + g["Ki_v"] / s) / (C * s + 1 / R))
            return pm_i, wc_i / (2 * np.pi), pm_v, wc_v / (2 * np.pi)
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
        _, pm_v, _, wc_v = ct.margin(cv * inner)
        return pm_i, wc_i / (2 * np.pi), pm_v, wc_v / (2 * np.pi)


def simulate_digital(g, t_end, vref, r_load):
    """Switched buck with the sampled PI (same plant integration as switching_simulation.simulate)."""
    dt = T / STEPS
    n = int(round(t_end / dt))
    t = np.arange(n) * dt
    iL = np.zeros(n)
    vo = np.zeros(n)
    d_hist = np.zeros(n)
    i, v = 0.0, 0.0
    int_i = int_v = 0.0
    ei_prev = ev_prev = 0.0
    d_now = 0.0      # duty applied in the current period
    d_next = 0.0     # duty computed in the current period, applied in the next one
    for k in range(n):
        tk = t[k]
        if k % STEPS == 0:
            d_now = d_next
            # sample at the start of the period and run the PI once
            ev = vref(tk) - v
            new_int_v = int_v + g["Ki_v"] * T / 2 * (ev + ev_prev)
            iref = g["Kp_v"] * ev + new_int_v
            ei = iref - i
            new_int_i = int_i + g["Ki_i"] * T / 2 * (ei + ei_prev)
            d_unsat = g["Kp_i"] * ei + new_int_i
            d_next = min(max(d_unsat, 0.0), D_MAX)
            if d_next == d_unsat:
                int_i, int_v = new_int_i, new_int_v
            ei_prev, ev_prev = ei, ev
        frac = (tk * FSW) % 1.0
        carrier = abs(2.0 * frac - 1.0)
        on = carrier < d_now
        if on:
            di = (VIN - v) / L
        else:
            di = -v / L if i > 0 else 0.0
        i = max(i + di * dt, 0.0)
        v += (i - v / r_load(tk)) / C * dt
        iL[k], vo[k], d_hist[k] = i, v, d_now
    return t, iL, vo, d_hist


def simulate_continuous(g, t_end, vref, r_load):
    return sw.simulate(L, C, FSW, t_end, ctrl=g, vref=vref, r_load=r_load)


T_STEP, T_LOAD, T_END = 1e-3, 20e-3, 26e-3
VREF = 12.0


def vref_fn(tk):
    return VREF if tk >= T_STEP else 0.0


def rload_fn(tk):
    return 0.8 if tk >= T_LOAD else 1.0


def metrics(t, iL, vo, d):
    """Step and load step metrics from the average over each period, and duty ripple."""
    n_per = len(vo) // STEPS
    vo_avg = vo[: n_per * STEPS].reshape(n_per, STEPS).mean(axis=1)
    t_avg = t[: n_per * STEPS].reshape(n_per, STEPS)[:, 0]
    band = 0.02 * VREF
    step = (t_avg >= T_STEP) & (t_avg < T_LOAD)
    overshoot = (vo_avg[step].max() - VREF) / VREF * 100
    out = np.where(np.abs(vo_avg[step] - VREF) > band)[0]
    settle = (t_avg[step][out[-1]] - T_STEP) * 1e3 if len(out) else 0.0
    load = t_avg >= T_LOAD
    dip = VREF - vo_avg[load].min()
    out_l = np.where(np.abs(vo_avg[load] - VREF) > band)[0]
    rec = (t_avg[load][out_l[-1]] - T_LOAD) * 1e3 if len(out_l) else 0.0
    # steady state before the load step: last 1 ms
    ss = (t >= T_LOAD - 1e-3) & (t < T_LOAD)
    d_ss = d[ss].reshape(-1, STEPS)
    duty_ripple_in_period = np.ptp(d_ss, axis=1).max()
    duty_spread = np.ptp(d_ss)
    vo_offset = vo[ss].mean() - VREF
    saturated = np.mean((d[t >= T_STEP] <= 0.0) | (d[t >= T_STEP] >= D_MAX))
    vo_ptp = np.ptp(vo[ss])
    return {"vo_ptp": vo_ptp, "overshoot": overshoot, "settle": settle, "dip": dip, "rec": rec,
            "duty_in_period": duty_ripple_in_period, "duty_spread": duty_spread,
            "vo_offset": vo_offset, "saturated": saturated, "vo_max": vo.max()}


def run_cases():
    cases = [
        ("continuous PI, analytic gains", ANALYTIC, False),
        ("digital PI, analytic gains", ANALYTIC, True),
        ("continuous PI, digital gains", DIGITAL, False),
        ("digital PI, digital gains", DIGITAL, True),
    ]
    out = []
    for name, g, digital in cases:
        sim = simulate_digital if digital else simulate_continuous
        t, iL, vo, d = sim(g, T_END, vref_fn, rload_fn)
        out.append({"name": name, "gains": g, "digital": digital,
                    "margins": loop_margins(g, digital),
                    "metrics": metrics(t, iL, vo, d), "t": t, "iL": iL, "vo": vo, "d": d})
    return out


def pm_sweep(fcs):
    """Current loop phase margin against crossover, README rule (zero at fc) and zero at fc / 4."""
    rows = []
    for fc in fcs:
        rows.append((fc,
                     loop_margins(rule_gains(fc, 1.0), False)[0],
                     loop_margins(rule_gains(fc, 1.0), True)[0],
                     loop_margins(rule_gains(fc, 4.0), True)[0]))
    return np.array(rows)


def make_figure(cases, sweep, path):
    colors = {"continuous PI, analytic gains": "#9a9a9a", "digital PI, analytic gains": "#c0392b",
              "continuous PI, digital gains": "#7fb3e0", "digital PI, digital gains": "#1f4e79"}
    fig, axes = plt.subplots(2, 2, figsize=(13, 8.2))

    ax = axes[0, 0]
    for c in cases:
        ms = c["t"] * 1e3
        ax.plot(ms, c["vo"], lw=0.8, color=colors[c["name"]], label=c["name"])
    ax.plot(ms, [vref_fn(tk) for tk in c["t"]], "k--", lw=0.7, label="reference")
    ax.axvline(T_LOAD * 1e3, color="grey", lw=0.6, ls=":")
    ax.set_xlabel("time [ms]")
    ax.set_ylabel("vo [V]")
    ax.set_title(f"0 to 12 V step at 1 ms, load 1 to 0.8 ohm at {T_LOAD * 1e3:.0f} ms", fontsize=10)
    ax.legend(fontsize=8, loc="upper right")

    ax = axes[0, 1]
    for c in cases:
        if c["name"] == "digital PI, analytic gains":
            continue
        t0 = T_LOAD - 0.5e-3
        win = (c["t"] >= t0) & (c["t"] < t0 + 4 * T)
        ax.plot((c["t"][win] - t0) * 1e6, c["d"][win], lw=1.0, color=colors[c["name"]], label=c["name"])
    ax.set_xlabel(f"time from {(T_LOAD - 0.5e-3) * 1e3:.1f} ms [us] (four switching periods)")
    ax.set_ylabel("duty cycle command")
    ax.set_title("Duty cycle in steady state", fontsize=10)
    ax.legend(fontsize=8, loc="upper right")

    ax = axes[1, 0]
    ax.plot(sweep[:, 0], sweep[:, 1], color="#9a9a9a", label="continuous, PI zero at fc")
    ax.plot(sweep[:, 0], sweep[:, 2], color="#c0392b", label="digital, PI zero at fc")
    ax.plot(sweep[:, 0], sweep[:, 3], color="#1f4e79", label="digital, PI zero at fc / 4")
    ax.axhline(0, color="#222222", lw=0.6)
    ax.axhline(45, color="#888888", lw=0.6, ls="--")
    ax.set_xlabel("current loop design crossover fc [Hz]")
    ax.set_ylabel("current loop phase margin [deg]")
    ax.set_title("Current loop phase margin, fsw = 20 kHz, one period of delay", fontsize=10)
    ax.legend(fontsize=8)

    ax = axes[1, 1]
    for c in cases:
        if c["name"] == "digital PI, analytic gains":
            continue
        win = (c["t"] >= T_LOAD - 1e-3) & (c["t"] < T_END)
        ax.plot(c["t"][win] * 1e3, c["vo"][win], lw=0.8, color=colors[c["name"]], label=c["name"])
    ax.axhline(VREF, color="k", lw=0.6, ls="--")
    ax.set_xlabel("time [ms]")
    ax.set_ylabel("vo [V]")
    ax.set_title(f"Load step 1 to 0.8 ohm at {T_LOAD * 1e3:.0f} ms", fontsize=10)
    ax.legend(fontsize=8, loc="lower right")

    for a in axes.flat:
        a.grid(alpha=0.3)
    fig.suptitle("Digital cascaded PI (Tustin, sampled at 20 kHz, one period of delay), simulation only", fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def main():
    IMAGES.mkdir(exist_ok=True)
    g = DIGITAL
    print("Digital gains (rule with fc_i = 1 kHz, PI zero at fc_i / 4): "
          f"Kp_i = {g['Kp_i']:.4f}, Ki_i = {g['Ki_i']:.1f}, Kp_v = {g['Kp_v']:.3f}, Ki_v = {g['Ki_v']:.0f}")
    cases = run_cases()
    print("\ncase                             PM_i [deg] fc_i [Hz] PM_v [deg] fc_v [Hz]")
    for c in cases:
        pm_i, fc_i, pm_v, fc_v = c["margins"]
        print(f"{c['name']:32s} {pm_i:9.1f} {fc_i:9.0f} {pm_v:9.1f} {fc_v:9.0f}")
    print("\ncase                             overshoot settle  dip   recover  duty ripple  duty spread  vo offset")
    print("                                   [%]      [ms]   [V]    [ms]    in period    over 1 ms     [mV]")
    for c in cases:
        m = c["metrics"]
        if c["name"] == "digital PI, analytic gains":
            print(f"{c['name']:32s} unstable: limit cycle, vo swings {m['vo_ptp']:.2f} V peak to peak, "
                  f"duty at a limit {m['saturated'] * 100:.0f}% of the time")
            continue
        print(f"{c['name']:32s} {m['overshoot']:7.2f} {m['settle']:7.2f} {m['dip']:6.2f} {m['rec']:7.2f}"
              f" {m['duty_in_period']:11.4f} {m['duty_spread']:12.4f} {m['vo_offset'] * 1e3:10.1f}")
    sweep = pm_sweep(np.arange(250, 3001, 125))
    make_figure(cases, sweep, IMAGES / "digital-pi.png")
    return cases


if __name__ == "__main__":
    main()
