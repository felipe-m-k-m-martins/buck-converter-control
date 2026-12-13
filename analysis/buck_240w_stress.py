"""Current stresses of the parts of the 240 W synchronous buck.

Simulation only, not tested on hardware: the 240 W prototype was sized but
not built. Uses the plant, the gains and the closed loop simulation of
buck_240w.py (ideal switches, inductor and capacitors).

For each bus voltage (26, 32 and 36 V) and the 1 ohm load this script gives
the RMS, average and peak currents of the high side and low side MOSFETs,
the inductor and the output capacitors, and the switching frequency part of
the bus capacitor current. It computes them in two ways:

1. closed form from the triangular inductor current: ripple
   dI = (Vin - Vo) D / (L fsw), peak Io + dI / 2, inductor RMS
   sqrt(Io^2 + dI^2 / 12), high side RMS sqrt(D) times that, low side RMS
   sqrt(1 - D) times that, output capacitor RMS dI / sqrt(12), bus capacitor
   RMS sqrt(D (Io^2 + dI^2 / 12) - (D Io)^2);
2. exact periodic steady state of the switched converter (matrix
   exponentials, the duty cycle that gives 15.5 V on average), sampled
   finely inside each switch interval, as a check of the formulas.

It also runs the closed loop of buck_240w.py with the 120 Hz bus ripple and
the 1 to 0.8 ohm load step and takes the highest inductor current, and
repeats the closed form at the ends of the 27 to 33 uH inductor range of the
README sizing.

Requires numpy, scipy, matplotlib and control.
Usage: python buck_240w_stress.py   (writes ../images/buck-240w-stress.png and
../analysis/results/buck_240w_stress.csv)
"""
import csv
from pathlib import Path

import numpy as np

import buck_240w as bk

ROOT = Path(__file__).resolve().parent.parent
IMAGES = ROOT / "images"
RESULTS = ROOT / "analysis" / "results"

# README sizing values that the results are compared with
L_RANGE = (27e-6, 33e-6)      # inductor range of the sizing
I_SAT_MIN = (22.0, 25.0)      # saturation current asked for the inductor
V_MOSFET = 75.0               # IRFB3077 drain to source voltage rating
RIPPLE_TARGET = 0.20          # inductor ripple of the sizing, fraction of Io
N_COUT = 2                    # 2 x 680 uF output capacitors
RIPPLE_WORST = 5.0            # harder bus ripple case of buck_240w.py, V peak to peak
N_FINE = 400                  # samples per switch interval for the exact waveforms


def closed_form(vin, r_load=bk.R_LOAD, vo=bk.VO, l_ind=bk.L, fsw=bk.FSW):
    """Currents of the ideal synchronous buck in steady state, triangular iL."""
    io = vo / r_load
    d = vo / vin
    di = (vin - vo) * d / (l_ind * fsw)
    il_rms2 = io ** 2 + di ** 2 / 12
    return {
        "duty": d, "io": io, "di": di,
        "il_peak": io + di / 2, "il_valley": io - di / 2, "il_rms": np.sqrt(il_rms2),
        "hs_rms": np.sqrt(d * il_rms2), "hs_avg": d * io,
        "ls_rms": np.sqrt((1 - d) * il_rms2), "ls_avg": (1 - d) * io,
        "cout_rms": di / np.sqrt(12),
        "cbus_rms": np.sqrt(d * il_rms2 - (d * io) ** 2),
        "bus_avg": d * io,
    }


def _period_map(plant, vin, d, r_load):
    """x(T) = A x(0) + b for one center-aligned PWM period with duty d."""
    segs = [((1 - d) * bk.T / 2, 0.0), (d * bk.T, vin), ((1 - d) * bk.T / 2, 0.0)]

    def run(x0, with_input):
        x = np.array(x0, dtype=float)
        for dt, u in segs:
            x, _ = plant.step(x, r_load, u if with_input else 0.0, dt)
        return x

    b = run([0.0, 0.0], True)
    a = np.column_stack([run([1.0, 0.0], False), run([0.0, 1.0], False)])
    return a, b, segs


def exact_steady_state(vin, r_load=bk.R_LOAD):
    """Periodic steady state of the switched converter with the duty cycle
    that gives VO on average. Returns the fine waveforms of one period and
    the weight of each sample (its share of the period)."""
    plant = bk.Plant()

    def solve(d):
        a, b, segs = _period_map(plant, vin, d, r_load)
        x0 = np.linalg.solve(np.eye(2) - a, b)
        t_all, il_all, vo_all, on_all, w_all = [], [], [], [], []
        x, t = x0.copy(), 0.0
        for dt, u in segs:
            h = dt / N_FINE
            for _ in range(N_FINE):
                t_all.append(t + h / 2)
                # value at the middle of the substep for a midpoint average
                xm, _ = plant.step(x, r_load, u, h / 2)
                il_all.append(xm[0])
                vo_all.append(xm[1])
                on_all.append(u > 0)
                w_all.append(h)
                x, _ = plant.step(x, r_load, u, h)
                t += h
        return (np.array(t_all), np.array(il_all), np.array(vo_all), np.array(on_all),
                np.array(w_all) / bk.T)

    d = bk.VO / vin
    for _ in range(6):
        w = solve(d)
        vo_mean = np.sum(w[2] * w[4])
        d *= bk.VO / vo_mean
    return d, w


def exact_currents(vin, r_load=bk.R_LOAD):
    d, (t, il, vo, on, wt) = exact_steady_state(vin, r_load)
    ic = il - vo / r_load
    i_hs = np.where(on, il, 0.0)
    i_ls = np.where(on, 0.0, il)

    def mean(x):
        return float(np.sum(x * wt))

    def rms(x):
        return float(np.sqrt(mean(x ** 2)))

    return {
        "duty": d, "vo_mean": mean(vo),
        "il_peak": float(il.max()), "il_valley": float(il.min()), "il_rms": rms(il),
        "hs_rms": rms(i_hs), "hs_avg": mean(i_hs),
        "ls_rms": rms(i_ls), "ls_avg": mean(i_ls),
        "cout_rms": rms(ic - mean(ic)),
        "cbus_rms": rms(i_hs - mean(i_hs)),
        "bus_avg": mean(i_hs),
        "wave": (t, il, i_hs, i_ls, ic),
    }


def closed_loop_peaks(vdc, ripple_pp):
    """Highest and lowest inductor current in the closed loop simulation of
    buck_240w.py: steady state with the bus ripple, then the load step."""
    g = bk.rule_gains(bk.VBUS_NOMINAL)
    rec = [(bk.WINDOW[0], bk.T_END)]
    res = bk.simulate(g, vdc, ripple_pp, bk.r_steps, record=rec)
    t, il, _ = res["dense"]
    steady = t < bk.T_LOAD_UP
    step = (t >= bk.T_LOAD_UP) & (t < bk.T_LOAD_DOWN)
    return {
        "peak_steady": float(il[steady].max()), "peak_step": float(il[step].max()),
        "valley_steady": float(il[steady].min()),
        "res": res,
    }


FIELDS = ["case", "vbus_V", "L_uH", "load_ohm", "duty", "il_ripple_pp_A", "il_peak_A", "il_rms_A",
          "hs_rms_A", "hs_avg_A", "ls_rms_A", "ls_avg_A", "cout_rms_total_A",
          "cout_rms_each_A", "cbus_hf_rms_A", "bus_avg_A", "vds_max_V"]


def _row(case, vin, l_ind, r_load, c, vds):
    return {
        "case": case, "vbus_V": vin, "L_uH": l_ind * 1e6, "load_ohm": r_load,
        "duty": c["duty"], "il_ripple_pp_A": c["il_peak"] - c["il_valley"],
        "il_peak_A": c["il_peak"], "il_rms_A": c["il_rms"],
        "hs_rms_A": c["hs_rms"], "hs_avg_A": c["hs_avg"],
        "ls_rms_A": c["ls_rms"], "ls_avg_A": c["ls_avg"],
        "cout_rms_total_A": c["cout_rms"], "cout_rms_each_A": c["cout_rms"] / N_COUT,
        "cbus_hf_rms_A": c["cbus_rms"], "bus_avg_A": c["bus_avg"], "vds_max_V": vds,
    }


def run():
    rows, exact, loops = [], {}, {}
    for vin in bk.VBUS_RANGE:
        cf = closed_form(vin)
        ex = exact_currents(vin)
        exact[vin] = ex
        rows.append(_row("closed_form", vin, bk.L, bk.R_LOAD, cf, vin))
        rows.append(_row("exact", vin, bk.L, bk.R_LOAD, ex, vin))
    for l_ind in L_RANGE:
        for vin in (bk.VBUS_RANGE[0], bk.VBUS_RANGE[-1]):
            rows.append(_row("inductor_range", vin, l_ind, bk.R_LOAD, closed_form(vin, l_ind=l_ind), vin))
    # 0.8 ohm load of the load step, steady state
    r_step = bk.R_LOAD * bk.LOAD_FACTOR
    for vin in bk.VBUS_RANGE:
        rows.append(_row("load_0.8_ohm", vin, bk.L, r_step, closed_form(vin, r_load=r_step), vin))
    for vdc in bk.VBUS_RANGE:
        for ripple in (bk.RIPPLE_60MF, RIPPLE_WORST):
            loops[(vdc, ripple)] = closed_loop_peaks(vdc, ripple)
    return {"rows": rows, "exact": exact, "loops": loops}


def make_figure(out, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(13, 8))

    ax = axes[0, 0]
    t, il, i_hs, i_ls, ic = out["exact"][36.0]["wave"]
    us = t * 1e6
    ax.plot(us, il, color="tab:red", lw=4, alpha=0.35, label="inductor")
    ax.plot(us, i_hs, color="tab:blue", lw=0.9, label="high side MOSFET")
    ax.plot(us, i_ls, color="tab:green", lw=0.9, ls="--", label="low side MOSFET")
    ax.plot(us, ic, color="tab:purple", lw=0.9, label="output capacitors")
    ax.set_xlabel("Time in the period (µs)")
    ax.set_ylabel("Current (A)")
    ax.set_title("Exact steady state, 36 V bus, 1 Ω")
    ax.legend(fontsize=8, loc="center right")

    ax = axes[0, 1]
    names = [("hs_rms_A", "high side RMS"), ("ls_rms_A", "low side RMS"), ("il_rms_A", "inductor RMS"),
             ("cbus_hf_rms_A", "bus capacitor RMS"), ("cout_rms_total_A", "output capacitors RMS")]
    ex = [r for r in out["rows"] if r["case"] == "exact"]
    x = np.arange(len(names))
    w = 0.26
    for k, r in enumerate(ex):
        ax.bar(x + (k - 1) * w, [r[n] for n, _ in names], w, label=f"bus {r['vbus_V']:.0f} V")
    ax.set_xticks(x)
    ax.set_xticklabels([lab for _, lab in names], rotation=15, fontsize=8)
    ax.set_ylabel("RMS current (A)")
    ax.set_title("RMS currents at 240 W")
    ax.legend(fontsize=8)

    ax = axes[1, 0]
    loop = out["loops"][(36.0, RIPPLE_WORST)]
    t, il, _ = loop["res"]["dense"]
    sel = t >= bk.T_LOAD_UP - 1e-3
    ax.plot((t[sel] - bk.T_LOAD_UP) * 1e3, il[sel], color="tab:red", lw=0.4)
    ax.axhspan(I_SAT_MIN[0], I_SAT_MIN[1], color="tab:orange", alpha=0.2,
               label="saturation current of the sizing, 22 to 25 A")
    ax.set_xlabel("Time from the load step (ms)")
    ax.set_ylabel("Inductor current (A)")
    ax.set_title(f"Load 1 Ω to 0.8 Ω and back, 36 V bus, {RIPPLE_WORST:.0f} V ripple")
    ax.set_ylim(0, 27)
    ax.legend(fontsize=8, loc="lower right")

    ax = axes[1, 1]
    vin = np.linspace(26, 36, 41)
    for l_ind, ls in ((L_RANGE[0], ":"), (bk.L, "-"), (L_RANGE[1], "--")):
        pk = [closed_form(v, l_ind=l_ind)["il_peak"] for v in vin]
        pk08 = [closed_form(v, l_ind=l_ind, r_load=bk.R_LOAD * bk.LOAD_FACTOR)["il_peak"] for v in vin]
        ax.plot(vin, pk, ls, color="tab:blue", label=f"1 Ω, {l_ind * 1e6:.1f} µH")
        ax.plot(vin, pk08, ls, color="tab:red", label=f"0.8 Ω, {l_ind * 1e6:.1f} µH")
    ax.axhspan(I_SAT_MIN[0], I_SAT_MIN[1], color="tab:orange", alpha=0.2)
    ax.set_xlabel("Bus voltage (V)")
    ax.set_ylabel("Peak inductor current (A)")
    ax.set_title("Steady state peak against bus voltage and inductance")
    ax.set_ylim(15, 26)
    ax.legend(fontsize=7, ncol=2, loc="center left", bbox_to_anchor=(0.0, 0.34))

    for ax in axes.flat:
        ax.grid(True, alpha=0.3)
    fig.suptitle("Current stresses of the 240 W synchronous buck (simulation only, not built)", fontsize=12)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def write_csv(path, out):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS + ["il_peak_closed_loop_A"])
        w.writeheader()
        for r in out["rows"]:
            w.writerow({k: (f"{v:.4f}" if isinstance(v, float) else v) for k, v in r.items()})
        for (vdc, ripple), lp in out["loops"].items():
            w.writerow({"case": f"closed_loop_ripple_{ripple:.2f}V", "vbus_V": vdc,
                        "L_uH": f"{bk.L * 1e6:.4f}", "load_ohm": "1 to 0.8",
                        "vds_max_V": f"{vdc + ripple / 2:.4f}",
                        "il_peak_closed_loop_A": f"{lp['peak_step']:.4f}",
                        "il_peak_A": f"{lp['peak_steady']:.4f}"})


def main(images=IMAGES, results=RESULTS):
    out = run()
    print("case            bus   L_uH  load  duty    dI    Ipk   IL_rms  HS_rms  LS_rms  Cout_rms  Cbus_rms  Ibus")
    for r in out["rows"]:
        print(f"{r['case']:15s} {r['vbus_V']:4.0f} {r['L_uH']:6.1f} {r['load_ohm']:5.2f} {r['duty']:.4f} "
              f"{r['il_ripple_pp_A']:5.2f} {r['il_peak_A']:6.2f} {r['il_rms_A']:7.3f} {r['hs_rms_A']:7.3f} "
              f"{r['ls_rms_A']:7.3f} {r['cout_rms_total_A']:9.3f} {r['cbus_hf_rms_A']:9.3f} {r['bus_avg_A']:5.2f}")
    for (vdc, ripple), lp in out["loops"].items():
        print(f"closed loop, bus {vdc:.0f} V with {ripple:.2f} V ripple: peak {lp['peak_steady']:.2f} A in steady state, "
              f"{lp['peak_step']:.2f} A with the 0.8 ohm step, highest drain voltage {vdc + ripple / 2:.2f} V")
    make_figure(out, Path(images) / "buck-240w-stress.png")
    write_csv(Path(results) / "buck_240w_stress.csv", out)
    return out


if __name__ == "__main__":
    main()
