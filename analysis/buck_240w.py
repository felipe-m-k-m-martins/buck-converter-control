"""Switched simulation of the 240 W synchronous buck of the bench prototype
sizing, at 100 kHz, with a 120 Hz ripple on the DC bus and the digital
cascaded PI designed with the same rule as the three operating points.

Simulation only, not tested on hardware: the 240 W prototype was sized but
not built.

Plant (values of the README sizing): 1 ohm load, 15.5 V output, L = 28.5 uH,
C = 2 x 680 uF, 100 kHz, DC bus 26 to 36 V (32 V nominal). The switches and
the inductor and capacitor are ideal (no on resistance, dead time, DCR or
ESR). In a synchronous buck the low side switch conducts whenever the high
side is off, so the inductor current can reverse and the converter stays in
continuous conduction.

The bus is a DC voltage plus a 120 Hz sine (full wave rectified 60 Hz
mains). The ripple of the 60 mF bus comes from the README sizing, where
28 mF give 2.5 V peak to peak at 120 Hz: the same bus current gives
2.5 V x 28 / 60 = 1.17 V with 60 mF. A sine has the fundamental of the
real sawtooth-like ripple but not its harmonics.

Controller: the digital cascaded PI of digital_pi.py (Tustin, sampled once
per period at the start of a center-aligned PWM period, duty cycle applied in
the next period, duty cycle limited to 0 to 0.95 with conditional
integration) with the gains of the digital rule of gains_per_point.py
(fc_i = fsw / 20, PI zero at fc_i / 4, fc_v = fc_i / 5, zero on the RC
pole), designed for the 32 V nominal bus.

The state is propagated exactly over each interval in which the switch state
and the bus voltage are constant (matrix exponential), so the duty cycle is
not quantized by an integration step. The bus voltage is held constant over
each switching period (10 us against the 8.3 ms period of the ripple).

Requires numpy, scipy, matplotlib and control.
Usage: python buck_240w.py   (writes ../images/buck-240w.png and
../analysis/results/buck_240w.csv)
"""
import csv
import warnings
from pathlib import Path

import numpy as np
from scipy.linalg import expm

ROOT = Path(__file__).resolve().parent.parent
IMAGES = ROOT / "images"
RESULTS = ROOT / "analysis" / "results"

# README sizing of the 240 W bench prototype
R_LOAD = 1.0
VO = 15.5
L = 28.5e-6
C = 2 * 680e-6
FSW = 100e3
T = 1.0 / FSW
VBUS_NOMINAL = 32.0
VBUS_RANGE = (26.0, 32.0, 36.0)
F_RIPPLE = 120.0
RIPPLE_60MF = 2.5 * 28e-3 / 60e-3      # V peak to peak, from the 28 mF / 2.5 V sizing
RIPPLE_SWEEP = (RIPPLE_60MF, 2.5, 5.0)  # V peak to peak
D_MAX = 0.95

# Test sequence
T_LOAD_UP, T_LOAD_DOWN = 40e-3, 50e-3
T_END = 60e-3
LOAD_FACTOR = 0.8
WINDOW = (T_LOAD_UP - 2 / F_RIPPLE, T_LOAD_UP)  # two ripple periods of steady state
BAND = 0.01  # settling band after the load steps, fraction of Vo


def rule_gains(vin, crossover_ratio=20.0, zero_ratio=4.0):
    """PI gains of the README rule family for this converter.

    Current loop: crossover fc_i = fsw / crossover_ratio, Kp_i = 2 pi fc_i L / Vin,
    PI zero at fc_i / zero_ratio. Voltage loop: fc_v = fc_i / 5, Kp_v = 2 pi fc_v C,
    zero on the RC pole. The default is the digital rule; (10, 1) is the README rule.
    """
    fc_i = FSW / crossover_ratio
    kp_i = 2 * np.pi * fc_i * L / vin
    ki_i = kp_i * 2 * np.pi * fc_i / zero_ratio
    fc_v = fc_i / 5
    kp_v = 2 * np.pi * fc_v * C
    ki_v = kp_v / (R_LOAD * C)
    return {"Kp_i": kp_i, "Ki_i": ki_i, "Kp_v": kp_v, "Ki_v": ki_v, "fc_i": fc_i, "fc_v": fc_v}


def sampled_margins(g, vin):
    """Phase margins [deg] and crossovers [Hz] of the sampled current and voltage
    loops with one period of delay, for a bus voltage vin (as in battery_sag.py)."""
    import control as ct

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        z = ct.tf([1, 0], [1], T)
        ci = g["Kp_i"] + g["Ki_i"] * T / 2 * (z + 1) / (z - 1)
        cv = g["Kp_v"] + g["Ki_v"] * T / 2 * (z + 1) / (z - 1)
        g_int = ct.c2d(ct.tf([vin / L], [1, 0]), T, "zoh")
        _, pm_i, _, wc_i = ct.margin(ci * g_int / z)
        stable_inner = bool(np.all(np.abs(ct.poles(ct.feedback(ci * g_int / z, 1))) < 1))
        a = np.array([[0, -1 / L], [1 / C, -1 / (R_LOAD * C)]])
        b = np.array([[vin / L], [0]])
        pd = ct.ss2tf(ct.c2d(ct.ss(a, b, np.eye(2), 0), T, "zoh"))
        g_id, g_vd = pd[0, 0], pd[1, 0]
        inner = ct.minreal(ci / z * g_vd / (1 + ci * g_id / z), verbose=False)
        _, pm_v, _, wc_v = ct.margin(cv * inner)
    if not stable_inner:
        pm_v, wc_v = np.nan, np.nan
    return pm_i, wc_i / (2 * np.pi), pm_v, wc_v / (2 * np.pi)


class Plant:
    """Exact propagation of the ideal synchronous buck, x = [iL, vo].

    The augmented matrix also integrates the state, so the average of iL and
    vo over each interval comes from the same matrix exponential."""

    def __init__(self):
        self._cache = {}

    def step(self, x, r, u, dt):
        """State after dt with load r and switch node voltage u held constant,
        and the integral of the state over dt."""
        if dt <= 0:
            return x, np.zeros(2)
        key = (r, dt)
        if key not in self._cache:
            m = np.zeros((5, 5))
            m[:2, :2] = [[0, -1 / L], [1 / C, -1 / (r * C)]]
            m[0, 2] = 1 / L
            m[3:5, :2] = np.eye(2)
            e = expm(m * dt)
            self._cache[key] = (e[:2, :2], e[:2, 2], e[3:5, :2], e[3:5, 2])
            if len(self._cache) > 20000:
                self._cache.clear()
        phi, gam, iphi, igam = self._cache[key]
        return phi @ x + gam * u, iphi @ x + igam * u


def bus_voltage(t, vdc, ripple_pp):
    return vdc + ripple_pp / 2 * np.sin(2 * np.pi * F_RIPPLE * t)


def simulate(g, vdc, ripple_pp, r_fn, t_end=T_END, closed_loop=True, record=()):
    """Switched synchronous buck with the sampled cascaded PI.

    Starts from steady state at the nominal output. With closed_loop=False the
    duty cycle is fixed at VO / vdc. record is a list of (t0, t1) windows in
    which the waveforms are sampled densely (40 points per period).
    Returns a dict with the period start times, the samples iL and vo at each
    period start, the period averages of iL and vo, the duty cycle and the bus
    voltage of each period, and the dense waveforms.
    """
    plant = Plant()
    n = int(round(t_end / T))
    x = np.array([VO / R_LOAD, VO])
    int_v = VO / R_LOAD
    int_i = VO / vdc
    ei_prev = ev_prev = 0.0
    d_now = d_next = VO / vdc
    out = {k: np.zeros(n) for k in ("t", "iL", "vo", "iL_avg", "vo_avg", "d", "vbus")}
    dense_t, dense_i, dense_v = [], [], []
    for k in range(n):
        tk = k * T
        r = r_fn(tk)
        vin = bus_voltage(tk + T / 2, vdc, ripple_pp)
        out["t"][k], out["iL"][k], out["vo"][k] = tk, x[0], x[1]
        if closed_loop:
            d_now = d_next
            ev = VO - x[1]
            new_int_v = int_v + g["Ki_v"] * T / 2 * (ev + ev_prev)
            iref = g["Kp_v"] * ev + new_int_v
            ei = iref - x[0]
            new_int_i = int_i + g["Ki_i"] * T / 2 * (ei + ei_prev)
            d_unsat = g["Kp_i"] * ei + new_int_i
            d_next = min(max(d_unsat, 0.0), D_MAX)
            if d_next == d_unsat:
                int_i, int_v = new_int_i, new_int_v
            ei_prev, ev_prev = ei, ev
        out["d"][k], out["vbus"][k] = d_now, vin
        # center-aligned PWM: off (1 - d) T / 2, on d T, off (1 - d) T / 2
        segs = [((1 - d_now) * T / 2, 0.0), (d_now * T, vin), ((1 - d_now) * T / 2, 0.0)]
        dense = any(a <= tk < b for a, b in record)
        acc = np.zeros(2)
        for dt, u in segs:
            if dense:
                m = max(int(round(40 * dt / T)), 1)
                ts = dense_t[-1] if dense_t and dense_t[-1] > tk else tk
                for _ in range(m):
                    x, integ = plant.step(x, r, u, dt / m)
                    acc += integ
                    ts += dt / m
                    dense_t.append(ts)
                    dense_i.append(x[0])
                    dense_v.append(x[1])
            else:
                x, integ = plant.step(x, r, u, dt)
                acc += integ
        out["iL_avg"][k], out["vo_avg"][k] = acc / T
    out["dense"] = (np.array(dense_t), np.array(dense_i), np.array(dense_v))
    return out


def component(t, x, f):
    """Amplitude of the component of x at frequency f over whole periods."""
    x = x - np.mean(x)
    s = np.mean(x * np.sin(2 * np.pi * f * t))
    c = np.mean(x * np.cos(2 * np.pi * f * t))
    return 2 * float(np.hypot(s, c))


def averaged_susceptibility(g, vin, f=F_RIPPLE, delay=1.5):
    """|vo / vbus| at f from the linear averaged model with the continuous PIs
    and a delay of `delay` periods in the duty cycle (sample and hold plus one
    period of computation)."""
    s = 2j * np.pi * f
    ci = g["Kp_i"] + g["Ki_i"] / s
    cv = g["Kp_v"] + g["Ki_v"] / s
    dly = np.exp(-s * delay * T)
    d0 = VO / vin
    # L s i = D vbus + Vin d - v ; C s v = i - v / R ; d = dly ci (cv (-v) - i)
    # -> i (L s + Vin dly ci) = D vbus - v (1 + Vin dly ci cv) ; i = v (C s + 1 / R)
    yc = C * s + 1 / R_LOAD
    v_over = d0 / (yc * (L * s + vin * dly * ci) + 1 + vin * dly * ci * cv)
    return float(abs(v_over))


def window_metrics(res, t0=WINDOW[0], t1=WINDOW[1]):
    """Steady state metrics over whole ripple periods between t0 and t1."""
    t = res["t"]
    sel = (t >= t0) & (t < t1)
    vo_avg, iL_avg, d = res["vo_avg"][sel], res["iL_avg"][sel], res["d"][sel]
    tt = t[sel] + T / 2
    out = {
        "vo_mean": float(vo_avg.mean()),
        "vo_120_pp": float(np.ptp(vo_avg)),
        "vo_120_amp": component(tt, vo_avg, F_RIPPLE),
        "iL_120_amp": component(tt, iL_avg, F_RIPPLE),
        "vbus_120_amp": component(tt, res["vbus"][sel], F_RIPPLE),
        "d_min": float(d.min()), "d_max": float(d.max()),
    }
    dt_, di_, dv_ = res["dense"]
    if len(dt_):
        win = (dt_ >= t0) & (dt_ < t1)
        out["iL_pp_max"] = float(_max_ptp_per_period(dt_[win], di_[win]))
        out["vo_sw_pp_max"] = float(_max_ptp_per_period(dt_[win], dv_[win] - np.interp(
            dt_[win], tt, vo_avg)))
    return out


def _max_ptp_per_period(t, x):
    k = np.floor(t / T + 1e-9).astype(int)
    return max(np.ptp(x[k == j]) for j in np.unique(k) if np.sum(k == j) > 10)


def load_metrics(res, vref=VO):
    """Largest deviation of the period average [V] and time outside the 2% band [ms]
    after the load step up and after the load step down."""
    out = {}
    for name, t0, t1 in (("up", T_LOAD_UP, T_LOAD_DOWN), ("down", T_LOAD_DOWN, T_END)):
        t = res["t"]
        win = (t >= t0 - T / 2) & (t < t1 - T / 2)
        dev = res["vo_avg"][win] - vref
        worst = dev[np.argmax(np.abs(dev))]
        outside = np.where(np.abs(dev) > BAND * vref)[0]
        settle = (t[win][outside[-1]] + T - t0) * 1e3 if len(outside) else 0.0
        out[name] = (float(worst), float(settle))
    return out


def r_steps(tk):
    return R_LOAD * LOAD_FACTOR if T_LOAD_UP <= tk < T_LOAD_DOWN else R_LOAD


def r_const(tk):
    return R_LOAD


def run():
    g = rule_gains(VBUS_NOMINAL)
    g_readme = rule_gains(VBUS_NOMINAL, 10.0, 1.0)
    margins = {v: sampled_margins(g, v) for v in VBUS_RANGE}
    readme_margin = sampled_margins(g_readme, VBUS_NOMINAL)

    rows = []
    nominal = None
    for vdc in VBUS_RANGE:
        for ripple_pp in RIPPLE_SWEEP:
            nominal_case = vdc == VBUS_NOMINAL and ripple_pp == RIPPLE_60MF
            rec = [WINDOW, (T_LOAD_UP - 1e-3, T_END)] if nominal_case else [WINDOW]
            res = simulate(g, vdc, ripple_pp, r_steps, record=rec)
            m = window_metrics(res)
            m.update(load_metrics(res))
            m["at_limit"] = bool(np.any((res["d"] >= D_MAX) | (res["d"] <= 0.0)))
            ol = simulate(g, vdc, ripple_pp, r_const, t_end=T_LOAD_UP, closed_loop=False)
            m_ol = window_metrics(ol)
            row = {"vdc": vdc, "ripple_pp": ripple_pp, "closed": m, "open": m_ol,
                   "model": averaged_susceptibility(g, vdc)}
            rows.append(row)
            if nominal_case:
                nominal = {"res": res, "open": ol, "row": row}
    return {"gains": g, "gains_readme": g_readme, "margins": margins,
            "readme_margin": readme_margin, "rows": rows, "nominal": nominal}


def make_figure(out, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    nom = out["nominal"]
    res, ol = nom["res"], nom["open"]
    fig, axes = plt.subplots(2, 2, figsize=(13, 8))

    ax = axes[0, 0]
    t0, t1 = WINDOW
    sel = (res["t"] >= t0) & (res["t"] < t1)
    sel_ol = (ol["t"] >= t0) & (ol["t"] < t1)
    ax.plot((ol["t"][sel_ol] - t0) * 1e3, ol["vo_avg"][sel_ol], color="tab:gray",
            label="fixed duty cycle (open loop)")
    ax.plot((res["t"][sel] - t0) * 1e3, res["vo_avg"][sel], color="tab:blue",
            label="digital cascaded PI")
    ax.set_xlabel("Time (ms)")
    ax.set_ylabel("Output voltage, period average (V)")
    ax.set_title(f"120 Hz ripple at the output, bus 32 V with {RIPPLE_60MF:.2f} V peak to peak")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)
    ax2 = ax.twinx()
    ax2.plot((res["t"][sel] - t0) * 1e3, res["vbus"][sel], color="tab:orange", lw=0.8, ls="--")
    ax2.set_ylabel("Bus voltage, dashed (V)", color="tab:orange")
    ax2.set_ylim(VBUS_NOMINAL - 1.5, VBUS_NOMINAL + 1.5)
    ax.set_zorder(ax2.get_zorder() + 1)
    ax.patch.set_visible(False)

    ax = axes[0, 1]
    dt_, di_, dv_ = res["dense"]
    w = (dt_ >= t1 - 3 * T) & (dt_ < t1)
    ax.plot((dt_[w] - t1 + 3 * T) * 1e6, di_[w], color="tab:red")
    ax.set_xlabel("Time (µs)")
    ax.set_ylabel("Inductor current (A)", color="tab:red")
    ax.set_title("Three switching periods in steady state (32 V bus)")
    ax.grid(True, alpha=0.3)
    ax2 = ax.twinx()
    ax2.plot((dt_[w] - t1 + 3 * T) * 1e6, (dv_[w] - VO) * 1e3, color="tab:blue")
    ax2.set_ylabel("Output voltage minus 15.5 V (mV)", color="tab:blue")

    ax = axes[1, 0]
    sel = res["t"] >= T_LOAD_UP - 2e-3
    tt = (res["t"][sel] - T_LOAD_UP) * 1e3
    ax.plot(tt, res["vo_avg"][sel], color="tab:blue", label="output voltage")
    ax.axhspan(VO * (1 - BAND), VO * (1 + BAND), color="tab:blue", alpha=0.1, label="±1% band")
    ax.set_xlabel("Time from the load step (ms)")
    ax.set_ylabel("Output voltage, period average (V)")
    ax.set_title("Load 1 Ω to 0.8 Ω and back, 32 V bus with 120 Hz ripple")
    ax.legend(fontsize=8, loc="upper right")
    ax.grid(True, alpha=0.3)
    ax2 = ax.twinx()
    ax2.plot(tt, res["iL_avg"][sel], color="tab:red", lw=0.8)
    ax2.set_ylabel("Inductor current, period average (A)", color="tab:red")

    ax = axes[1, 1]
    for vdc, mk in zip(VBUS_RANGE, ("o", "s", "^")):
        rr = [r for r in out["rows"] if r["vdc"] == vdc]
        x = [r["ripple_pp"] for r in rr]
        ax.plot(x, [r["closed"]["vo_120_pp"] * 1e3 for r in rr], mk + "-",
                label=f"PI, bus {vdc:.0f} V")
        ax.plot(x, [r["open"]["vo_120_pp"] * 1e3 for r in rr], mk + ":", color="gray",
                label=f"fixed duty, bus {vdc:.0f} V")
    ax.set_yscale("log")
    ax.set_xlabel("Bus ripple at 120 Hz, peak to peak (V)")
    ax.set_ylabel("Output ripple at 120 Hz, peak to peak (mV)")
    ax.set_title("Rejection of the bus ripple")
    ax.legend(fontsize=7, ncol=2)
    ax.grid(True, which="both", alpha=0.3)

    fig.suptitle("240 W synchronous buck at 100 kHz with the digital cascaded PI "
                 "(simulation only, not built)", fontsize=12)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


FIELDS = ["vbus_dc_V", "bus_ripple_pp_V", "iL_ripple_pp_A", "vo_mean_V", "vo_120Hz_pp_mV", "vo_120Hz_pp_open_loop_mV",
          "rejection_dB", "averaged_model_rejection_dB", "duty_min", "duty_max",
          "load_up_dev_V", "load_up_settle_ms", "load_down_dev_V", "load_down_settle_ms"]


def write_csv(path, out):
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(FIELDS)
        for r in out["rows"]:
            c, o = r["closed"], r["open"]
            rej = 20 * np.log10(c["vo_120_amp"] / c["vbus_120_amp"])
            w.writerow([f"{r['vdc']:.1f}", f"{r['ripple_pp']:.3f}", f"{c['iL_pp_max']:.3f}",
                        f"{c['vo_mean']:.4f}",
                        f"{c['vo_120_pp'] * 1e3:.3f}", f"{o['vo_120_pp'] * 1e3:.1f}",
                        f"{rej:.1f}", f"{20 * np.log10(r['model']):.1f}",
                        f"{c['d_min']:.4f}", f"{c['d_max']:.4f}",
                        f"{c['up'][0]:.3f}", f"{c['up'][1]:.2f}",
                        f"{c['down'][0]:.3f}", f"{c['down'][1]:.2f}"])


def main(images=IMAGES, results=RESULTS):
    out = run()
    g = out["gains"]
    print("Digital rule gains for the 32 V bus: "
          f"Kp_i = {g['Kp_i']:.4f}, Ki_i = {g['Ki_i']:.1f}, Kp_v = {g['Kp_v']:.4f}, Ki_v = {g['Ki_v']:.1f}")
    for v, (pm_i, f_i, pm_v, f_v) in out["margins"].items():
        print(f"Sampled margins at {v:.0f} V: current {pm_i:.1f} deg at {f_i / 1e3:.2f} kHz, "
              f"voltage {pm_v:.1f} deg at {f_v / 1e3:.2f} kHz")
    pm = out["readme_margin"]
    print(f"README rule, sampled current loop margin: {pm[0]:.1f} deg")
    print("bus  ripple  iL_pp  vo_mean  vo120pp_mV  open_mV  rej_dB  model_dB  d_min  d_max  up_dev  up_ms  "
          "down_dev  down_ms")
    for r in out["rows"]:
        c, o = r["closed"], r["open"]
        rej = 20 * np.log10(c["vo_120_amp"] / c["vbus_120_amp"])
        print(f"{r['vdc']:4.0f} {r['ripple_pp']:7.2f} {c['iL_pp_max']:6.2f} {c['vo_mean']:8.4f} {c['vo_120_pp'] * 1e3:11.3f} "
              f"{o['vo_120_pp'] * 1e3:8.1f} {rej:7.1f} {20 * np.log10(r['model']):9.1f} "
              f"{c['d_min']:.3f} {c['d_max']:.3f} {c['up'][0]:7.3f} {c['up'][1]:6.2f} "
              f"{c['down'][0]:8.3f} {c['down'][1]:7.2f}")
    nc = out["nominal"]["row"]["closed"]
    print(f"Nominal: iL ripple {nc['iL_pp_max']:.2f} A ({nc['iL_pp_max'] / (VO / R_LOAD) * 100:.1f}%), "
          f"switching ripple of vo {nc['vo_sw_pp_max'] * 1e3:.2f} mV")
    make_figure(out, Path(images) / "buck-240w.png")
    write_csv(Path(results) / "buck_240w.csv", out)
    return out


if __name__ == "__main__":
    main()
