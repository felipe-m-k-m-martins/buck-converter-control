"""Monte Carlo of the component tolerances of the voltage channel.

Simulation only, not tested on hardware: the measurement board was not built
or measured. The channel is the one of measurement_board.py (revision 3.0
values): divider R1, R2, R3, HCPL-7520 isolation amplifier and the TLV2471
offset and gain stage R4 to R7 with the 5 V reference.

Tolerances drawn for every simulated board, each uniform between its limits:
- the seven resistors, 1%;
- HCPL-7520 gain, VREF / 0.512 V/V within 5% (datasheet AV02-0956EN, gain
  tolerance at 25 degC);
- HCPL-7520 input offset voltage, -6 mV to 6 mV (same datasheet, VOS is the
  input voltage that gives VREF / 2 at the output).
The 5 V reference is taken as exact, and the temperature drift, the
nonlinearity of the HCPL-7520 and the op amp errors are left out.

For each board the output is a straight line, vout = gain * Vmeas + offset.
The firmware reads Vmeas = 40 / 3 * vout, so a board that differs from the
nominal line gives a voltage error. The script gives the spread of the gain
and of the offset, the error at 0 V and at 40 V before calibration, the share
of each tolerance in the spread, and the boards whose output leaves the
0 to 3.3 V range (op amp at its 0 V rail, or ADC above full scale).

Requires numpy and matplotlib.
Usage: python tolerance_mc.py
"""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import measurement_board as mb

HERE = Path(__file__).resolve().parent
IMAGES = HERE.parent / "images"
RESULTS = HERE / "results"

N_BOARDS = 100_000
SEED = 1
TOL_R = 0.01
TOL_ISO_GAIN = 0.05
VOS_MAX = 6e-3
V_FULL = 40.0
SCALE = 40.0 / 3.0          # firmware scale, volts at the input per volt at the ADC
ADC_FULL_SCALE = 3.3


def channel(r, k_iso, vos, vref=mb.VREF):
    """Gain and offset of the channel for arrays of component values.

    r is a dict with R1 to R7. Returns (gain in V/V, offset in V).
    """
    k_div = r["R3"] / (r["R1"] + r["R2"] + r["R3"])
    k_plus = r["R5"] / (r["R4"] + r["R5"])
    stage = (1 + r["R7"] / r["R6"]) * k_plus
    gain = stage * k_iso * k_div
    offset = stage * (vref / 2 - k_iso * vos) - r["R7"] / r["R6"] * vref
    return gain, offset


def nominal():
    r = {"R1": mb.R1, "R2": mb.R2, "R3": mb.R3, "R4": mb.R4,
         "R5": mb.R5, "R6": mb.R6, "R7": mb.R7}
    return channel(r, mb.k_iso, 0.0)


def draw(n, rng, resistors=True, iso_gain=True, iso_offset=True):
    """Random boards; each flag turns one group of tolerances on or off."""
    nom = {"R1": mb.R1, "R2": mb.R2, "R3": mb.R3, "R4": mb.R4,
           "R5": mb.R5, "R6": mb.R6, "R7": mb.R7}
    r = {}
    for name, value in nom.items():
        f = rng.uniform(-TOL_R, TOL_R, n) if resistors else np.zeros(n)
        r[name] = value * (1 + f)
    g = rng.uniform(-TOL_ISO_GAIN, TOL_ISO_GAIN, n) if iso_gain else np.zeros(n)
    vos = rng.uniform(-VOS_MAX, VOS_MAX, n) if iso_offset else np.zeros(n)
    return channel(r, mb.k_iso * (1 + g), vos)


def summary(gain, offset):
    """Spread of the gain and offset and the voltage error before calibration."""
    g0, o0 = nominal()
    err0 = SCALE * offset                         # reading at 0 V
    err40 = SCALE * (gain * V_FULL + offset) - V_FULL
    return {
        "gain_mean": float(gain.mean()),
        "gain_std_pct": float(100 * gain.std() / g0),
        "gain_min_pct": float(100 * (gain.min() / g0 - 1)),
        "gain_max_pct": float(100 * (gain.max() / g0 - 1)),
        "offset_mean_mV": float(1e3 * offset.mean()),
        "offset_std_mV": float(1e3 * offset.std()),
        "offset_min_mV": float(1e3 * offset.min()),
        "offset_max_mV": float(1e3 * offset.max()),
        "err0_p99_V": float(np.percentile(np.abs(err0), 99)),
        "err40_p99_V": float(np.percentile(np.abs(err40), 99)),
        "err40_max_V": float(np.abs(err40).max()),
    }


def main(images=IMAGES, results=RESULTS, n=N_BOARDS):
    images = Path(images)
    results = Path(results)
    images.mkdir(parents=True, exist_ok=True)
    results.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    g0, o0 = nominal()

    cases = {
        "all": dict(),
        "resistors only": dict(iso_gain=False, iso_offset=False),
        "HCPL-7520 gain only": dict(resistors=False, iso_offset=False),
        "HCPL-7520 offset only": dict(resistors=False, iso_gain=False),
    }
    rows = []
    boards = {}
    for name, flags in cases.items():
        gain, offset = draw(n, rng, **flags)
        boards[name] = (gain, offset)
        row = {"case": name}
        row.update(summary(gain, offset))
        rows.append(row)

    gain, offset = boards["all"]
    # Output clipped at 0 V by the op amp rail when the offset is negative:
    # readings below -offset / gain are lost.
    neg = offset < 0
    dead_zone = np.where(neg, -offset / gain, 0.0)
    top = gain * V_FULL + offset
    clip = {
        "share_negative_offset": float(neg.mean()),
        "dead_zone_p99_V": float(np.percentile(dead_zone, 99)),
        "dead_zone_max_V": float(dead_zone.max()),
        "share_above_adc_at_40V": float((top > ADC_FULL_SCALE).mean()),
        "max_output_at_40V": float(top.max()),
    }

    with open(results / "tolerance_mc.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
        f.write("\n")
        for key, value in clip.items():
            f.write(f"{key},{value}\n")

    # Figure: gain and offset histograms, error band before calibration
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.3))
    ax = axes[0]
    ax.hist(100 * (gain / g0 - 1), bins=80, color="C0")
    ax.set_xlabel("gain deviation from nominal [%]")
    ax.set_ylabel("boards")
    ax.set_title(f"Gain ({n:,} simulated boards)")
    ax = axes[1]
    ax.hist(1e3 * offset, bins=80, color="C1")
    ax.axvline(1e3 * o0, color="k", lw=1, label=f"nominal {1e3 * o0:.1f} mV")
    ax.axvline(0, color="C3", lw=1, ls="--", label="0 V rail")
    ax.set_xlabel("output offset [mV]")
    ax.set_title("Offset")
    ax.legend(fontsize=8)
    ax = axes[2]
    vin = np.linspace(0, V_FULL, 81)
    sample = slice(0, 20_000)
    read = SCALE * np.maximum(np.outer(gain[sample], vin) + offset[sample, None], 0.0)
    err = read - vin
    for q, alpha in ((99, 0.25), (90, 0.45)):
        lo = np.percentile(err, (100 - q) / 2, axis=0)
        hi = np.percentile(err, 100 - (100 - q) / 2, axis=0)
        ax.fill_between(vin, lo, hi, color="C2", alpha=alpha, lw=0, label=f"{q}% of boards")
    ax.plot(vin, SCALE * (g0 * vin + o0) - vin, "k", lw=1, label="nominal values")
    ax.set_xlabel("measured voltage [V]")
    ax.set_ylabel("reading error before calibration [V]")
    ax.set_title("Error of the reading, X = 40/3 Vout")
    ax.legend(fontsize=8, loc="lower left")
    for ax in axes:
        ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(images / "tolerance-mc.png", dpi=110)
    plt.close(fig)

    return rows, clip


if __name__ == "__main__":
    g0, o0 = nominal()
    print(f"Nominal: gain {g0:.6f} V/V, offset {o0 * 1e3:.2f} mV")
    rows, clip = main()
    for row in rows:
        print(f"{row['case']}: gain std {row['gain_std_pct']:.2f}%"
              f" (range {row['gain_min_pct']:+.2f}% to {row['gain_max_pct']:+.2f}%),"
              f" offset {row['offset_mean_mV']:.2f} mV std {row['offset_std_mV']:.2f} mV"
              f" (range {row['offset_min_mV']:.1f} to {row['offset_max_mV']:.1f} mV),"
              f" error p99 at 0 V {row['err0_p99_V']:.3f} V, at 40 V {row['err40_p99_V']:.3f} V"
              f" (max {row['err40_max_V']:.3f} V)")
    for key, value in clip.items():
        print(f"{key}: {value:.4f}")
