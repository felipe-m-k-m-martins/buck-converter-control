"""Estimate of the losses and efficiency of the buck at the three operating points.

Estimate only, simulation only, not tested on hardware. The design of the
README fixes the inductor, the capacitor, the switching frequency and the duty
cycle of each point, but not the semiconductors, so the device parameters
below are EXAMPLE values of the order of a 60 V class MOSFET, a Schottky diode
and a power inductor, chosen for this estimate. They are not the data of a
specific part and nothing here was measured. The point of the script is the
split of the losses between the parts and how it changes from 12 to 120 W,
and the sweeps show how much the result depends on the example values.

Losses of the converter as built in the switched simulation (high side switch
and freewheeling diode), in continuous conduction, with the triangular
inductor current of each point (average Io = Vo / R, ripple dI):

- switch conduction: Rds_on * D * (Io^2 + dI^2 / 12);
- switch transitions: Vin / 2 * (I_valley * t_r + I_peak * t_f) * fsw, with the
  current at turn on and turn off at the bottom and the top of the ripple;
- node capacitance: (Coss + Cj) * Vin^2 / 2 * fsw, the charge of the switch
  output capacitance and of the diode junction capacitance lost at every turn on;
- gate drive: Qg * Vgs * fsw (taken from the gate driver supply);
- diode conduction: (1 - D) * (Vf0 * Io + Rd * (Io^2 + dI^2 / 12)), Schottky
  diode, so no reverse recovery;
- inductor copper: DCR * (Io^2 + dI^2 / 12); core loss is left out, since the
  flux swing at 5% ripple is small;
- output capacitor: ESR * dI^2 / 12.

The same estimate is also given for a synchronous version with a second,
identical MOSFET in place of the diode, with a dead time at each edge during
which the body diode carries the current (reverse recovery left out).

With the conduction drops the duty cycle that gives Vo is a little higher
than Vo / Vin; the script gives it from the averaged model,

    Vo = D (Vin - Rds_on Io) - (1 - D) (Vf0 + Rd Io) - DCR Io,

and the RMS currents of the formulas are checked against the exact periodic
steady state of the switched converter of esr_ripple.py.

Requires numpy, scipy and matplotlib.
Usage: python losses.py [--no-figure]
Writes ../images/losses.png and ../analysis/results/losses.csv.
"""
import argparse
import csv
from pathlib import Path

import numpy as np

import esr_ripple as er

ROOT = Path(__file__).resolve().parent.parent
IMAGES = ROOT / "images"
RESULTS = ROOT / "analysis" / "results"
VIN = 24.0

# name, P [W], Vo [V], duty, fsw [Hz], L [H], C [F] (design table of the README)
POINTS = [
    ("12 W", 12.0, 3.46, 0.144, 20e3, 820e-6, 220e-6),
    ("60 W", 60.0, 7.75, 0.323, 20e3, 682e-6, 220e-6),
    ("120 W", 120.0, 10.96, 0.456, 50e3, 220e-6, 71e-6),
]

# EXAMPLE device parameters for the estimate, not the data of a specific part
EXAMPLE = {
    "rds_on": 25e-3,    # MOSFET on resistance at operating temperature [ohm]
    "t_r": 25e-9,       # current rise time at turn on [s]
    "t_f": 25e-9,       # current fall time at turn off [s]
    "coss": 250e-12,    # MOSFET output capacitance, energy equivalent at 24 V [F]
    "qg": 35e-9,        # total gate charge [C]
    "vgs": 12.0,        # gate drive voltage [V]
    "vf0": 0.40,        # Schottky diode threshold voltage [V]
    "rd": 15e-3,        # Schottky diode slope resistance [ohm]
    "cj": 400e-12,      # Schottky diode junction capacitance [F]
    "dcr": 30e-3,       # inductor winding resistance [ohm]
    "esr": 50e-3,       # output capacitor ESR [ohm]
    "dead_time": 100e-9,  # dead time at each edge, synchronous version [s]
    "vsd": 0.8,         # body diode forward voltage, synchronous version [V]
}

RDS_SWEEP = [10e-3, 25e-3, 50e-3]
VF_SWEEP = [0.30, 0.40, 0.55, 0.70]
DCR_SWEEP = [10e-3, 30e-3, 60e-3]
PARTS = ("switch conduction", "switch transitions", "node capacitance", "gate drive",
         "diode or low side", "inductor copper", "capacitor ESR")


def operating_point(P, Vo, fsw, L):
    """Load resistance, output current and inductor ripple (peak to peak) of one point."""
    R = Vo ** 2 / P
    io = Vo / R
    duty = Vo / VIN
    di = Vo * (1 - duty) / (L * fsw)
    return R, io, di


def loss_duty(io, p=EXAMPLE, vo=None, synchronous=False):
    """Duty cycle that gives vo with the conduction drops of the averaged model."""
    if synchronous:
        # low side MOSFET in place of the diode: Vo = D Vin - Rds Io - DCR Io
        return (vo + io * (p["rds_on"] + p["dcr"])) / VIN
    return (vo + p["vf0"] + io * (p["rd"] + p["dcr"])) / (VIN - io * p["rds_on"] + p["vf0"] + p["rd"] * io)


def losses(Vo, fsw, io, di, p=EXAMPLE, synchronous=False):
    """Loss of each part [W] for one operating point."""
    d = loss_duty(io, p, Vo, synchronous)
    i2 = io ** 2 + di ** 2 / 12.0        # mean square of the triangular inductor current
    i_valley, i_peak = io - di / 2, io + di / 2
    out = {
        "switch conduction": p["rds_on"] * d * i2,
        "switch transitions": VIN / 2 * (i_valley * p["t_r"] + i_peak * p["t_f"]) * fsw,
        "inductor copper": p["dcr"] * i2,
        "capacitor ESR": p["esr"] * di ** 2 / 12.0,
    }
    if synchronous:
        t_dead = 2 * p["dead_time"] * fsw          # fraction of the period on the body diode
        out["node capacitance"] = 2 * p["coss"] * VIN ** 2 / 2 * fsw
        out["gate drive"] = 2 * p["qg"] * p["vgs"] * fsw
        out["diode or low side"] = p["rds_on"] * (1 - d - t_dead) * i2 + p["vsd"] * io * t_dead
    else:
        out["node capacitance"] = (p["coss"] + p["cj"]) * VIN ** 2 / 2 * fsw
        out["gate drive"] = p["qg"] * p["vgs"] * fsw
        out["diode or low side"] = (1 - d) * (p["vf0"] * io + p["rd"] * i2)
    return out, d


def estimate(p=EXAMPLE, synchronous=False):
    rows = []
    for name, P, Vo, _, fsw, L, _ in POINTS:
        R, io, di = operating_point(P, Vo, fsw, L)
        parts, d = losses(Vo, fsw, io, di, p, synchronous)
        total = sum(parts.values())
        rows.append({"name": name, "P": P, "Vo": Vo, "io": io, "di": di, "fsw": fsw, "duty": d,
                     "parts": parts, "total": total, "eff": P / (P + total)})
    return rows


def rms_check():
    """Switch and diode RMS currents from the formulas and from the exact switched steady state."""
    out = []
    for name, P, Vo, D, fsw, L, C in POINTS:
        R = Vo ** 2 / P
        t, iL, _, _ = er.steady_state(L, C, R, 0.0, D, fsw)
        T = t[-1]
        on = t < D * T
        w = np.diff(t)
        mid = 0.5 * (iL[1:] + iL[:-1])
        on_mid = on[:-1]
        sw_sim = np.sqrt(np.sum(mid[on_mid] ** 2 * w[on_mid]) / T)
        dio_sim = np.sqrt(np.sum(mid[~on_mid] ** 2 * w[~on_mid]) / T)
        io = float(np.sum(mid * w) / T)
        di = float(iL.max() - iL.min())
        i2 = io ** 2 + di ** 2 / 12
        out.append({"name": name, "switch_sim": sw_sim, "switch_formula": np.sqrt(D * i2),
                    "diode_sim": dio_sim, "diode_formula": np.sqrt((1 - D) * i2)})
    return out


def sweep():
    """Efficiency of each point for the sweeps of Rds_on, of the diode threshold and of the DCR."""
    out = {"rds": {}, "vf": {}, "dcr": {}}
    for r in RDS_SWEEP:
        out["rds"][r] = [row["eff"] for row in estimate({**EXAMPLE, "rds_on": r})]
    for v in VF_SWEEP:
        out["vf"][v] = [row["eff"] for row in estimate({**EXAMPLE, "vf0": v})]
    for r in DCR_SWEEP:
        out["dcr"][r] = [row["eff"] for row in estimate({**EXAMPLE, "dcr": r})]
    return out


def make_figure(path, base, sync, sw):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.8), dpi=130, gridspec_kw={"width_ratios": [1.5, 1.0]})
    colors = ["#1f4e79", "#5b8db8", "#a9c6e0", "#7f8c8d", "#c0392b", "#2e8b57", "#e6a23c"]
    ax = axes[0]
    labels, x = [], []
    for k, (rb, rs) in enumerate(zip(base, sync)):
        for j, (row, tag) in enumerate(((rb, "diode"), (rs, "sync."))):
            pos = 3 * k + j
            bottom = 0.0
            for c, part in zip(colors, PARTS):
                v = row["parts"][part]
                ax.bar(pos, v, bottom=bottom, color=c, width=0.8,
                       label=part if (k == 0 and j == 0) else None)
                bottom += v
            ax.text(pos, bottom, f"{row['total']:.2f} W\n{row['eff'] * 100:.1f}%", ha="center",
                    va="bottom", fontsize=7.5)
            x.append(pos)
            labels.append(f"{row['name']}\n{tag}")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("Loss [W]")
    ax.set_ylim(0, max(r["total"] for r in base) * 1.25)
    ax.set_title("Loss of each part and efficiency (example device parameters)", fontsize=9)
    ax.legend(fontsize=7, frameon=False, loc="upper left")

    ax = axes[1]
    names = [r["name"] for r in base]
    for k, (name, c) in enumerate(zip(names, ("#7f8c8d", "#1f4e79", "#c0392b"))):
        ax.plot(VF_SWEEP, [sw["vf"][v][k] * 100 for v in VF_SWEEP], color=c, marker="o", ms=4, label=name)
    ax.axvline(EXAMPLE["vf0"], color="#888888", lw=0.7, ls=":")
    ax.set_xlabel("Diode threshold voltage Vf0 [V]")
    ax.set_ylabel("Efficiency [%]")
    ax.set_title("Efficiency against the diode threshold (other values fixed)", fontsize=9)
    ax.legend(fontsize=8, frameon=False)
    for a in axes:
        for side in ("top", "right"):
            a.spines[side].set_visible(False)
        a.tick_params(labelsize=8)
    fig.suptitle("Loss estimate at the three operating points, 24 V input "
                 "(estimate with example parameters, not measured)", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path)
    plt.close(fig)


def write_csv(path, base, sync):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["point", "rectifier", "duty"] + [f"{p.replace(' ', '_')}_W" for p in PARTS]
                   + ["total_W", "efficiency"])
        for rows, tag in ((base, "diode"), (sync, "synchronous")):
            for r in rows:
                w.writerow([r["name"], tag, f"{r['duty']:.4f}"] + [f"{r['parts'][p]:.4f}" for p in PARTS]
                           + [f"{r['total']:.4f}", f"{r['eff']:.4f}"])


def main(images=IMAGES, results=RESULTS, figure=True):
    base = estimate()
    sync = estimate(synchronous=True)
    print("Estimate with EXAMPLE device parameters (not a specific part, not measured):")
    print("  " + ", ".join(f"{k} {v:g}" for k, v in EXAMPLE.items()))
    for rows, tag in ((base, "diode rectifier"), (sync, "synchronous rectifier")):
        print(f"\n{tag}")
        print(f"{'point':6s} {'Io':>6s} {'dI':>6s} {'duty':>7s} " + " ".join(f"{p[:12]:>12s}" for p in PARTS)
              + f" {'total':>7s} {'eff.':>6s}")
        for r in rows:
            print(f"{r['name']:6s} {r['io']:6.2f} {r['di']:6.3f} {r['duty']:7.4f} "
                  + " ".join(f"{r['parts'][p]:12.3f}" for p in PARTS)
                  + f" {r['total']:7.3f} {r['eff'] * 100:5.1f}%")

    print("\nRMS currents: formula against the exact switched steady state [A]")
    for c in rms_check():
        print(f"{c['name']:6s} switch {c['switch_formula']:.4f} / {c['switch_sim']:.4f}, "
              f"diode {c['diode_formula']:.4f} / {c['diode_sim']:.4f}")

    sw = sweep()
    print("\nefficiency [%] for 12, 60 and 120 W")
    for r, effs in sw["rds"].items():
        print(f"  Rds_on {r * 1e3:4.0f} mOhm: " + ", ".join(f"{e * 100:.1f}" for e in effs))
    for v, effs in sw["vf"].items():
        print(f"  Vf0 {v:.2f} V: " + ", ".join(f"{e * 100:.1f}" for e in effs))
    for r, effs in sw["dcr"].items():
        print(f"  DCR {r * 1e3:4.0f} mOhm: " + ", ".join(f"{e * 100:.1f}" for e in effs))

    out = Path(results) / "losses.csv"
    write_csv(out, base, sync)
    print(f"\nwrote {out}")
    if figure:
        make_figure(Path(images) / "losses.png", base, sync, sw)
    return base, sync, sw


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--no-figure", action="store_true")
    args = parser.parse_args()
    main(figure=not args.no_figure)
