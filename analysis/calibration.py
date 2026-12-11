"""Two-point calibration of the measurement board channels from measured pairs.

Simulation and tool only, not tested on hardware: the measurement board was
not built or measured, so no real calibration data exist yet. The example
data written by this script are synthetic: they come from simulated boards of
tolerance_mc.py and are marked as synthetic in the CSV.

A calibration pair is a reference value read on a meter at the channel input
(V or A) and the ADC code read by the microcontroller at the same time. For
each board and channel the script takes the lowest and the highest pair that
are not clipped (ADC code away from 0 and from full scale), draws the straight
line through them and gives the two firmware constants of
    X = k * code + b
in V or A per ADC step and in V or A. The other pairs are used as a check:
their residual is the error left after calibration.

The second part is a Monte Carlo over simulated boards: for several choices
of the two calibration voltages it gives the error of the calibrated reading
over 0 to 40 V caused by the 12-bit quantization of the two calibration
codes, and the share of boards on which the low point is lost at the 0 V rail
of the op amp.

Requires numpy and matplotlib.
Usage:
    python calibration.py                      synthetic example and Monte Carlo
    python calibration.py --pairs FILE.csv     constants for measured pairs
The CSV layout is the one of hardware/measurement-board/calibration_template.csv.
"""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import tolerance_mc as tm

HERE = Path(__file__).resolve().parent
IMAGES = HERE.parent / "images"
RESULTS = HERE / "results"
TEMPLATE = HERE.parent / "hardware" / "measurement-board" / "calibration_template.csv"

ADC_BITS = 12
ADC_MAX = 2 ** ADC_BITS - 1
LSB = tm.ADC_FULL_SCALE / 2 ** ADC_BITS     # volts per ADC step
K_NOMINAL = tm.SCALE * LSB                  # V or A per ADC step with the nominal scale
CLIP_MARGIN = 2                             # codes this close to 0 or full scale are taken as clipped

FIELDS = ["board", "channel", "reference", "unit", "adc_code", "samples", "source", "note"]

# Calibration voltage pairs compared in the Monte Carlo
POINT_CHOICES = [(0.0, 40.0), (2.0, 38.0), (5.0, 35.0), (10.0, 30.0)]
N_BOARDS_MC = 20_000
SEED = 2
EXAMPLE_POINTS = [0.0, 2.0, 5.0, 10.0, 20.0, 30.0, 35.0, 38.0, 40.0]
EXAMPLE_BOARDS = 4


def adc_code(vout):
    """ADC code for an output voltage: op amp output limited at its 0 V rail,
    12-bit conversion with rounding and saturation at full scale."""
    v = np.maximum(np.asarray(vout, dtype=float), 0.0)
    return np.clip(np.round(v / LSB), 0, ADC_MAX)


def is_clipped(code):
    code = np.asarray(code, dtype=float)
    return (code <= CLIP_MARGIN) | (code >= ADC_MAX - CLIP_MARGIN)


def two_point(ref, code):
    """Constants k, b of X = k * code + b through the lowest and highest
    usable pairs. Returns k, b and the indices of the two pairs used."""
    ref = np.asarray(ref, dtype=float)
    code = np.asarray(code, dtype=float)
    ok = np.flatnonzero(~is_clipped(code))
    if len(ok) < 2:
        raise ValueError("fewer than two pairs away from the ends of the ADC range")
    lo = ok[np.argmin(ref[ok])]
    hi = ok[np.argmax(ref[ok])]
    if ref[hi] == ref[lo] or code[hi] == code[lo]:
        raise ValueError("the two calibration pairs must differ")
    k = (ref[hi] - ref[lo]) / (code[hi] - code[lo])
    b = ref[lo] - k * code[lo]
    return k, b, int(lo), int(hi)


def load_pairs(path):
    """Rows of a calibration CSV that have both a reference and an ADC code."""
    rows = []
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            if (r.get("reference") or "").strip() and (r.get("adc_code") or "").strip():
                rows.append(r)
    return rows


def calibrate(rows):
    """Constants and residuals for every board and channel in the rows."""
    groups = {}
    for r in rows:
        groups.setdefault((r["board"], r["channel"]), []).append(r)
    out = []
    for (board, channel), items in sorted(groups.items()):
        ref = np.array([float(r["reference"]) for r in items])
        code = np.array([float(r["adc_code"]) for r in items])
        k, b, lo, hi = two_point(ref, code)
        clipped = is_clipped(code)
        check = [i for i in range(len(items)) if i not in (lo, hi) and not clipped[i]]
        resid = [k * code[i] + b - ref[i] for i in check]
        out.append({
            "board": board, "channel": channel, "unit": items[0].get("unit", ""),
            "k_per_code": k, "b": b,
            "low_point": ref[lo], "high_point": ref[hi],
            "gain_vs_nominal_pct": 100 * (k / K_NOMINAL - 1),
            "pairs_used_as_check": len(check),
            "pairs_clipped": int(clipped.sum()),
            "max_residual": max((abs(x) for x in resid), default=0.0),
            "source": items[0].get("source", ""),
        })
    return out


def synthetic_pairs(n_boards=EXAMPLE_BOARDS, seed=SEED):
    """Synthetic calibration pairs of the voltage channel of simulated boards.

    The reference is taken as exact and the code is the rounded ADC code with
    no noise. Returns the rows and the true gain and offset of each board.
    """
    rng = np.random.default_rng(seed)
    gain, offset = tm.draw(n_boards, rng)
    rows = []
    for i in range(n_boards):
        for v in EXAMPLE_POINTS:
            rows.append({
                "board": f"sim-{i + 1}", "channel": "voltage", "reference": f"{v:g}",
                "unit": "V", "adc_code": f"{adc_code(gain[i] * v + offset[i]):.0f}",
                "samples": "1", "source": "synthetic",
                "note": "synthetic example from tolerance_mc.py, not a measurement",
            })
    return rows, gain, offset


def calibrated_error(gain, offset, v_lo, v_hi, v=np.linspace(0, tm.V_FULL, 401)):
    """Largest error over 0 to 40 V of the reading calibrated at v_lo and v_hi.

    The reading is X = k * vout / LSB + b, with k and b from the rounded codes
    of the two calibration points; the reading itself is not quantized, so
    the result is the error of the constants alone. Points of the range where
    the output is at the 0 V rail are left out. Boards whose low point is at
    the rail give NaN.
    """
    c_lo = adc_code(gain * v_lo + offset)
    c_hi = adc_code(gain * v_hi + offset)
    k = (v_hi - v_lo) / (c_hi - c_lo)
    b = v_lo - k * c_lo
    vout = gain[:, None] * v[None, :] + offset[:, None]
    reading = k[:, None] * vout / LSB + b[:, None]
    err = np.where(vout > CLIP_MARGIN * LSB, np.abs(reading - v[None, :]), 0.0)
    worst = err.max(axis=1)
    lost = is_clipped(c_lo)
    worst[lost] = np.nan
    return worst, lost


def monte_carlo(n=N_BOARDS_MC, seed=SEED):
    rng = np.random.default_rng(seed + 1)
    gain, offset = tm.draw(n, rng)
    rows = []
    errors = {}
    for v_lo, v_hi in POINT_CHOICES:
        worst, lost = calibrated_error(gain, offset, v_lo, v_hi)
        errors[(v_lo, v_hi)] = worst
        ok = worst[~lost]
        rows.append({
            "low_V": v_lo, "high_V": v_hi,
            "share_low_point_lost": float(lost.mean()),
            "error_median_mV": float(1e3 * np.median(ok)),
            "error_p99_mV": float(1e3 * np.percentile(ok, 99)),
            "error_max_mV": float(1e3 * ok.max()),
        })
    return rows, errors


def write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def example(images=IMAGES, results=RESULTS):
    images = Path(images)
    results = Path(results)
    images.mkdir(parents=True, exist_ok=True)
    pairs, gain, offset = synthetic_pairs()
    write_csv(results / "calibration_synthetic_pairs.csv", [{k: r[k] for k in FIELDS} for r in pairs])
    consts = calibrate(pairs)
    write_csv(results / "calibration_synthetic_constants.csv", consts)
    mc_rows, errors = monte_carlo()
    write_csv(results / "calibration_mc.csv", mc_rows)

    print("Synthetic example (simulated boards, not measurements)")
    for c, g, o in zip(consts, gain, offset):
        print(f"  {c['board']}: k = {c['k_per_code'] * 1e3:.4f} mV/code"
              f" ({c['gain_vs_nominal_pct']:+.2f}% from nominal), b = {c['b'] * 1e3:+.1f} mV,"
              f" points {c['low_point']:g} and {c['high_point']:g} V, {c['pairs_clipped']} clipped,"
              f" largest residual {c['max_residual'] * 1e3:.1f} mV (true gain {g:.5f} V/V,"
              f" offset {o * 1e3:+.1f} mV)")
    print(f"Monte Carlo, {N_BOARDS_MC} simulated boards, quantization of the two calibration codes")
    for r in mc_rows:
        print(f"  {r['low_V']:g} and {r['high_V']:g} V: low point lost on"
              f" {100 * r['share_low_point_lost']:.1f}% of boards; error of the constants"
              f" median {r['error_median_mV']:.1f} mV, 99% {r['error_p99_mV']:.1f} mV,"
              f" max {r['error_max_mV']:.1f} mV")

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))
    v = np.linspace(0, tm.V_FULL, 401)
    ax = axes[0]
    for i, c in enumerate(consts):
        sel = [r for r in pairs if r["board"] == c["board"]]
        ref = np.array([float(r["reference"]) for r in sel])
        code = np.array([float(r["adc_code"]) for r in sel])
        ax.plot(ref, code, "o", color=f"C{i}", label=c["board"])
        vout = np.maximum(gain[i] * v + offset[i], 0)
        ax.plot(v, vout / LSB, "-", color=f"C{i}", lw=0.8)
    ax.plot(v, v / K_NOMINAL, "k:", label="nominal scale")
    ax.set_xlabel("reference voltage [V]")
    ax.set_ylabel("ADC code")
    ax.set_title("Synthetic calibration pairs (simulated boards)")
    ax.legend(fontsize=8)
    ax = axes[1]
    for i, c in enumerate(consts):
        code = adc_code(gain[i] * v + offset[i])
        before = np.abs(K_NOMINAL * code - v)
        after = np.abs(c["k_per_code"] * code + c["b"] - v)
        ax.semilogy(v, 1e3 * np.maximum(before, 1e-4), ":", color=f"C{i}")
        ax.semilogy(v, 1e3 * np.maximum(after, 1e-4), "-", color=f"C{i}", lw=0.8, label=c["board"])
    ax.axhline(1e3 * K_NOMINAL, color="0.4", lw=0.8, ls="--", label="one ADC step")
    ax.set_xlabel("input voltage [V]")
    ax.set_ylabel("|reading error| [mV]")
    ax.set_ylim(0.1, 1e4)
    ax.set_title("Error before (dotted) and after (solid) calibration")
    ax.legend(fontsize=8, loc="upper right", ncol=2)
    ax = axes[2]
    labels = []
    data = []
    for (v_lo, v_hi), worst in errors.items():
        ok = worst[~np.isnan(worst)]
        data.append(1e3 * ok)
        lost = 100 * np.isnan(worst).mean()
        labels.append(f"{v_lo:g} and {v_hi:g} V\n({lost:.0f}% lost)")
    ax.boxplot(data, whis=(1, 99), showfliers=False)
    ax.set_xticks(range(1, len(labels) + 1), labels)
    ax.set_ylabel("largest error over 0 to 40 V [mV]")
    ax.set_title("Error of the constants from the 12-bit codes")
    for ax in axes:
        ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(images / "calibration.png", dpi=110)
    plt.close(fig)
    return consts, mc_rows, gain, offset


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--pairs", type=Path, help="CSV of measured pairs")
    args = parser.parse_args(argv)
    if args.pairs is None:
        return example()
    rows = load_pairs(args.pairs)
    if not rows:
        print(f"{args.pairs}: no rows with both a reference and an ADC code")
        return []
    consts = calibrate(rows)
    for c in consts:
        print(f"{c['board']} {c['channel']}: X = {c['k_per_code']:.6g} * code + {c['b']:.6g}"
              f" {c['unit']} (points {c['low_point']:g} and {c['high_point']:g},"
              f" largest residual {c['max_residual']:.4g} on {c['pairs_used_as_check']} check pairs)")
    out = args.pairs.with_name(args.pairs.stem + "_constants.csv")
    write_csv(out, consts)
    print(f"constants written to {out}")
    return consts


if __name__ == "__main__":
    main()
