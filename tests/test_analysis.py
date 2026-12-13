"""Tests of the Python analysis scripts.

Each test runs a script or its functions and checks the numbers quoted in the
README. Figures are written to a temporary folder, not to images/.
"""
import contextlib
import csv
import io
import os
import re
import runpy
import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

ANALYSIS = Path(__file__).resolve().parents[1] / "analysis"
sys.path.insert(0, str(ANALYSIS))

import measurement_board as mb  # noqa: E402
import switching_simulation as sw  # noqa: E402


def run_script(name):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        runpy.run_path(str(ANALYSIS / name), run_name="__main__")
    return out.getvalue()


def numbers(text):
    return [float(x) for x in re.findall(r"-?\d+(?:\.\d+)?", text)]


# verify_cascade.py

@pytest.fixture(scope="module")
def cascade_output():
    pytest.importorskip("control")
    return run_script("verify_cascade.py")


def test_inner_loop_margin(cascade_output):
    line = next(l for l in cascade_output.splitlines() if l.startswith("Inner loop"))
    pm, fc = numbers(line)
    assert pm == pytest.approx(51.8, abs=0.1)
    assert fc == pytest.approx(2500, rel=0.03)


def test_outer_loop_margin(cascade_output):
    line = next(l for l in cascade_output.splitlines() if l.startswith("Outer loop"))
    pm, fc = numbers(line)
    assert pm == pytest.approx(90.0, abs=0.1)
    assert fc == pytest.approx(400, rel=0.01)


def test_cascade_step(cascade_output):
    line = next(l for l in cascade_output.splitlines() if "step" in l)
    _, _, overshoot, _, settling = numbers(line)
    assert overshoot == pytest.approx(0.04, abs=0.01)
    assert settling == pytest.approx(1.5, abs=0.05)


# measurement_board.py

def test_voltage_channel():
    assert mb.gain_v == pytest.approx(0.07465, rel=1e-4)
    assert mb.offset_v * 1e3 == pytest.approx(3.5, abs=0.05)
    assert mb.gain_v * 40 + mb.offset_v == pytest.approx(2.99, abs=0.005)
    assert (mb.R1 + mb.R2 + mb.R3) / 1e6 == pytest.approx(2.613, abs=1e-3)
    assert (mb.gain_v / 0.075 - 1) * 100 == pytest.approx(-0.47, abs=0.01)


def test_current_channel_and_filter():
    assert mb.gain_i * 40 == pytest.approx(3.0)
    assert 0.04 ** 2 * mb.R_BURDEN == pytest.approx(0.12)
    assert mb.fc / 1e3 == pytest.approx(40.8, abs=0.05)
    assert mb.lsb / 0.075 * 1e3 == pytest.approx(10.7, abs=0.05)


def test_measurement_board_prints():
    text = run_script("measurement_board.py")
    assert "40.8 kHz" in text
    assert "-0.47%" in text


# switching_simulation.py

@pytest.fixture
def tmp_images(tmp_path, monkeypatch):
    monkeypatch.setattr(sw, "IMAGES", tmp_path)
    return tmp_path


def test_open_loop_ripple(tmp_images):
    rows = sw.open_loop_ripple()
    expected = {12: (5.3, 0.17), 60: (5.0, 0.15), 120: (5.0, 0.21)}
    for P, v, i, di, dv in rows:
        assert di == pytest.approx(expected[P][0], abs=0.05)
        assert dv == pytest.approx(expected[P][1], abs=0.005)
        assert dv < 1.0
        assert v * i == pytest.approx(P, rel=0.02)
    assert (tmp_images / "switching-ripple.png").exists()


def test_closed_loop(tmp_images):
    overshoot, settle, dip, rec = sw.closed_loop()
    assert overshoot == pytest.approx(0.05, abs=0.01)
    assert settle == pytest.approx(1.5, abs=0.05)
    assert dip == pytest.approx(0.9, abs=0.05)
    assert rec == pytest.approx(1.65, abs=0.05)
    assert (tmp_images / "switching-closed-loop.png").exists()


def test_simulate_fixed_duty_average():
    # Continuous conduction: the average output approaches D * Vin.
    t, iL, vo, _ = sw.simulate(220e-6, 470e-6, 20e3, 0.03, duty=0.5, r_load=lambda _t: 1.0)
    last = t >= t[-1] - 5 / 20e3
    assert vo[last].mean() == pytest.approx(0.5 * sw.VIN, rel=0.01)
    assert np.all(iL >= 0)


# esr_ripple.py

def test_esr_ripple():
    import esr_ripple as er

    rows = er.ripple_table()
    for P, *_ in er.POINTS:
        dv = [r["dv_pct"] for r in rows if r["P"] == P]
        assert all(b > a for a, b in zip(dv, dv[1:]))
        assert dv[0] < 0.2
        di0 = [r["di_pct"] for r in rows if r["P"] == P and r["esr"] == 0.0][0]
        assert 4.9 < di0 < 5.4
    limits = [er.esr_at_limit(*p) for p in er.POINTS]
    assert limits == pytest.approx([0.236, 0.251, 0.252], abs=0.002)


# digital_pi.py

def test_digital_pi(tmp_path, monkeypatch):
    pytest.importorskip("control")
    import digital_pi as dp

    monkeypatch.setattr(dp, "IMAGES", tmp_path)
    cases = {c["name"]: c for c in dp.main()}
    assert (tmp_path / "digital-pi.png").exists()

    # The continuous analysis reproduces verify_cascade.py.
    pm_i, _, pm_v, _ = cases["continuous PI, analytic gains"]["margins"]
    assert pm_i == pytest.approx(51.8, abs=0.2)
    assert pm_v == pytest.approx(90.0, abs=0.1)
    # With one period of delay the analytic current loop is unstable.
    assert cases["digital PI, analytic gains"]["margins"][0] < 0
    assert cases["digital PI, analytic gains"]["metrics"]["saturated"] > 0.2
    # The digital gains are stable with margin.
    pm_i, fc_i, pm_v, _ = cases["digital PI, digital gains"]["margins"]
    assert pm_i == pytest.approx(48.6, abs=0.5)
    assert fc_i == pytest.approx(1033, rel=0.02)
    assert pm_v == pytest.approx(78.4, abs=0.5)

    m_dig = cases["digital PI, digital gains"]["metrics"]
    m_cont = cases["continuous PI, analytic gains"]["metrics"]
    # The continuous PI with the analytic gains matches switching_simulation.py.
    assert m_cont["overshoot"] == pytest.approx(0.05, abs=0.01)
    assert m_cont["settle"] == pytest.approx(1.5, abs=0.05)
    # The sampled controller holds the duty cycle constant within each period
    # and the ripple no longer reaches it.
    assert m_dig["duty_in_period"] == 0.0
    assert m_dig["duty_spread"] < 0.005
    assert m_cont["duty_in_period"] > 0.1
    assert m_dig["overshoot"] == pytest.approx(2.87, abs=0.1)
    assert m_dig["settle"] == pytest.approx(4.8, abs=0.1)
    assert abs(m_dig["vo_offset"]) < 0.02


# soft_start.py

def test_soft_start_and_current_limit(tmp_path, monkeypatch):
    pytest.importorskip("control")
    import soft_start as ss

    monkeypatch.setattr(ss, "IMAGES", tmp_path)
    cases, sweep = ss.main()
    assert (tmp_path / "soft-start.png").exists()
    m = {c["name"]: c["metrics"] for c in cases}
    step, step_lim = m["step, no current limit"], m["step, limit 18 A"]
    ramp, ramp_lim = m["5 ms ramp, no current limit"], m["5 ms ramp, limit 18 A"]

    # Start up with a step matches the digital PI case of digital_pi.py.
    assert step["overshoot"] == pytest.approx(2.87, abs=0.1)
    assert step["settle"] == pytest.approx(4.85, abs=0.1)
    # The ramp halves the overshoot and lowers the peak current a little.
    assert ramp["overshoot"] == pytest.approx(1.44, abs=0.1)
    assert ramp["iL_peak_start"] < step["iL_peak_start"] < 13.5
    # At start up the current stays under the limit, so the limit changes nothing there.
    assert step_lim["limited_start_ms"] == 0.0
    assert step_lim["iL_peak_start"] == pytest.approx(step["iL_peak_start"])
    # Overload: without the limit the current climbs above 40 A and the output
    # overshoots by about 90% when the load comes back.
    assert step["iL_peak_over"] > 40
    assert step["overshoot_after"] > 80
    # With the limit the average current holds at 18 A and vo at 18 A x 0.25 ohm.
    for lim in (step_lim, ramp_lim):
        assert lim["iL_avg_over"] == pytest.approx(18.0, abs=0.1)
        assert lim["vo_avg_over"] == pytest.approx(4.5, abs=0.05)
        assert lim["iL_peak_over"] == pytest.approx(23.2, abs=0.3)
        assert lim["overshoot_after"] == pytest.approx(11.7, abs=0.5)
    # Longer ramps give less overshoot.
    assert np.all(np.diff(sweep[:, 2]) < 0)


# gains_per_point.py

def test_gains_per_point(tmp_path):
    pytest.importorskip("control")
    import gains_per_point as gp

    with contextlib.redirect_stdout(io.StringIO()):
        rows, example = gp.main(images=tmp_path)
    assert (tmp_path / "gains-per-point.png").exists()
    # the rule reproduces the worked example of the README
    assert example["Kp_i"] == pytest.approx(0.115, abs=0.001)
    assert example["Ki_i"] == pytest.approx(1445, rel=0.005)
    assert example["Kp_v"] == pytest.approx(1.18, abs=0.005)
    assert example["Ki_v"] == pytest.approx(2510, rel=0.005)
    assert example["overshoot"] == pytest.approx(0.04, abs=0.01)
    assert example["settling"] * 1e3 == pytest.approx(1.5, abs=0.05)

    by = {(r["rule"], r["name"]): r for r in rows}
    expected = {
        ("analytic", "12 W"): (0.4294, 5395, 0.5529, 2519),
        ("analytic", "60 W"): (0.3571, 4487, 0.5529, 2511),
        ("analytic", "120 W"): (0.2880, 9047, 0.4461, 6277),
        ("digital", "12 W"): (0.2147, 337.2, 0.2765, 1260),
        ("digital", "60 W"): (0.1785, 280.5, 0.2765, 1255),
        ("digital", "120 W"): (0.1440, 565.4, 0.2231, 3138),
    }
    for key, (kp_i, ki_i, kp_v, ki_v) in expected.items():
        r = by[key]
        assert r["Kp_i"] == pytest.approx(kp_i, rel=1e-3)
        assert r["Ki_i"] == pytest.approx(ki_i, rel=1e-3)
        assert r["Kp_v"] == pytest.approx(kp_v, rel=1e-3)
        assert r["Ki_v"] == pytest.approx(ki_v, rel=1e-3)
        assert r["pm_v"] == pytest.approx(90.0, abs=0.1)
        if key[0] == "analytic":
            assert r["pm_i"] == pytest.approx(51.8, abs=0.1)
            assert r["dpm_i"] == pytest.approx(-15.5, abs=0.2)
            assert np.isnan(r["dpm_v"])
        else:
            assert r["pm_i"] == pytest.approx(76.3, abs=0.1)
            assert r["dpm_i"] == pytest.approx(48.6, abs=0.2)
            assert 79 < r["dpm_v"] < 82
            assert r["d_peak"] < 0.95 and r["d_min"] > 0.0
    # with the README rule a 0 to Vo step asks for more than the duty limit at 60 and 120 W
    assert by[("analytic", "60 W")]["d_peak"] == pytest.approx(1.62, abs=0.01)
    assert by[("analytic", "120 W")]["d_peak"] == pytest.approx(1.53, abs=0.01)


# battery_sag.py

def test_battery_sag(tmp_path):
    pytest.importorskip("control")
    import battery_sag as bs

    with contextlib.redirect_stdout(io.StringIO()):
        rows = bs.main(images=tmp_path, results=tmp_path)
    assert (tmp_path / "battery-sag.png").exists()
    assert (tmp_path / "battery_sag.csv").exists()
    by = {r["name"]: r for r in rows}
    expected_sag = {"12 W": (-1.56, 0.0), "60 W": (-1.94, 0.0), "120 W": (-2.51, 0.20)}
    for name, (dev_pct, settle) in expected_sag.items():
        r = by[name]
        dev, st = r["sag"]["sag"]
        assert dev / r["Vo"] * 100 == pytest.approx(dev_pct, abs=0.05)
        assert st == pytest.approx(settle, abs=0.06)
        # the current loop gain is proportional to Vin: lower crossover and a little more margin at 21 V
        assert r["margins_24"][0] == pytest.approx(48.6, abs=0.2)
        assert r["margins_21"][0] == pytest.approx(50.2, abs=0.2)
        assert r["margins_21"][1] < r["margins_24"][1]
        # the duty cycle moves to Vo / 21 V and the output returns to the reference
        assert r["sag"]["duty_after"] == pytest.approx(r["Vo"] / 21.0, abs=0.005)
        assert abs(r["sag"]["vo_error_after"]) < 0.01
        for key in ("sag", "flat"):
            assert not r[key]["at_limit"]
            # a 25% load step gives a dip of about 14% and an overshoot of about 16% at every point
            assert -14.8 < r[key]["up"][0] / r["Vo"] * 100 < -13.8
            assert 15.7 < r[key]["down"][0] / r["Vo"] * 100 < 16.8
    # the 120 W point recovers faster because it switches at 50 kHz
    assert by["120 W"]["sag"]["up"][1] < 1.2 < by["12 W"]["sag"]["up"][1] < 2.8
    # the load steps at 21 V behave almost like at 24 V
    for r in rows:
        assert r["sag"]["up"][0] == pytest.approx(r["flat"]["up"][0], rel=0.03)


# losses.py

def test_losses(tmp_path):
    import losses as ls

    with contextlib.redirect_stdout(io.StringIO()):
        base, sync, sw = ls.main(images=tmp_path, results=tmp_path)
    assert (tmp_path / "losses.png").exists()
    assert (tmp_path / "losses.csv").exists()
    expected = {"12 W": (1.774, 87.1, 0.733, 94.2), "60 W": (5.028, 92.3, 3.429, 94.6),
                "120 W": (8.583, 93.3, 7.031, 94.5)}
    for rb, rs in zip(base, sync):
        total, eff, total_sync, eff_sync = expected[rb["name"]]
        assert rb["total"] == pytest.approx(total, abs=0.005)
        assert rb["eff"] * 100 == pytest.approx(eff, abs=0.05)
        assert rs["total"] == pytest.approx(total_sync, abs=0.005)
        assert rs["eff"] * 100 == pytest.approx(eff_sync, abs=0.05)
        # the conduction drops ask for a little more duty cycle than Vo / Vin
        assert rb["duty"] > rb["Vo"] / ls.VIN
        assert sum(rb["parts"].values()) == pytest.approx(rb["total"])
    # the diode is the largest loss at 12 and 60 W, the inductor copper at 120 W
    by = {r["name"]: r["parts"] for r in base}
    assert max(by["12 W"], key=by["12 W"].get) == "diode or low side"
    assert max(by["60 W"], key=by["60 W"].get) == "diode or low side"
    assert max(by["120 W"], key=by["120 W"].get) == "inductor copper"
    # the RMS formulas match the exact switched steady state
    for c in ls.rms_check():
        assert c["switch_formula"] == pytest.approx(c["switch_sim"], rel=1e-3)
        assert c["diode_formula"] == pytest.approx(c["diode_sim"], rel=1e-3)
    # efficiency falls with the diode threshold, most at 12 W
    drop = [sw["vf"][0.30][k] - sw["vf"][0.70][k] for k in range(3)]
    assert drop[0] > drop[1] > drop[2] > 0


# hardware/measurement-board/sim/voltage_channel.cir (needs ngspice)

@pytest.mark.skipif(shutil.which("ngspice") is None and os.environ.get("REQUIRE_NGSPICE") != "1",
                    reason="ngspice not installed")
def test_voltage_channel_ngspice(tmp_path):
    sim_dir = Path(__file__).resolve().parents[1] / "hardware" / "measurement-board" / "sim"
    sys.path.insert(0, str(sim_dir))
    import run_voltage_channel as vc

    res, dc, tran, ac = vc.simulate()
    vc.make_figure(tmp_path / "voltage-channel-sim.png", dc, tran, ac, res)
    assert (tmp_path / "voltage-channel-sim.png").exists()
    # DC: same transfer function as measurement_board.py
    assert res["gain"] == pytest.approx(mb.gain_v, rel=1e-4)
    assert res["offset"] == pytest.approx(mb.offset_v, abs=1e-5)
    assert res["full_scale"] == pytest.approx(2.99, abs=0.005)
    # step: set by the R8, C18 filter, op amp slewing at 1.5 V/us
    assert res["rise_10_90"] * 1e6 == pytest.approx(8.7, abs=0.1)
    assert res["settle_up_lsb"] * 1e6 == pytest.approx(33.1, abs=0.3)
    assert res["opamp_max_slope"] / 1e6 == pytest.approx(1.5, abs=0.02)
    assert res["overshoot"] < 1e-4
    # frequency response: the filter sets the bandwidth, close to 40.8 kHz
    assert res["f3db_rc"] / 1e3 == pytest.approx(40.8, abs=0.05)
    assert res["f3db_out"] / 1e3 == pytest.approx(40.7, abs=0.1)
    assert res["f3db_stage"] / 1e6 == pytest.approx(1.58, abs=0.01)


# tolerance_mc.py

def test_tolerance_monte_carlo(tmp_path):
    import tolerance_mc as tm
    g0, o0 = tm.nominal()
    assert g0 == pytest.approx(mb.gain_v, rel=1e-9)
    assert o0 == pytest.approx(mb.offset_v, rel=1e-9)
    rows, clip = tm.main(images=tmp_path, results=tmp_path)
    assert (tmp_path / "tolerance-mc.png").exists()
    assert (tmp_path / "tolerance_mc.csv").exists()
    by = {r["case"]: r for r in rows}
    assert by["all"]["gain_std_pct"] == pytest.approx(3.0, abs=0.05)
    assert by["all"]["offset_std_mV"] == pytest.approx(55.1, abs=0.5)
    assert by["resistors only"]["gain_std_pct"] == pytest.approx(0.80, abs=0.02)
    assert by["resistors only"]["offset_std_mV"] == pytest.approx(18.2, abs=0.3)
    assert by["HCPL-7520 gain only"]["gain_max_pct"] <= 5.0 + 1e-9
    assert by["HCPL-7520 offset only"]["offset_std_mV"] == pytest.approx(52.0, abs=0.5)
    assert by["all"]["err40_p99_V"] == pytest.approx(3.07, abs=0.05)
    assert clip["share_negative_offset"] == pytest.approx(0.483, abs=0.01)
    assert clip["dead_zone_p99_V"] == pytest.approx(1.39, abs=0.03)
    assert clip["share_above_adc_at_40V"] == 0.0


# calibration.py

def test_two_point_recovers_a_line():
    import calibration as cal
    ref = np.array([2.0, 10.0, 20.0, 38.0])
    code = 100 + 90 * ref
    k, b, lo, hi = cal.two_point(ref, code)
    assert (lo, hi) == (0, 3)
    assert k == pytest.approx(1 / 90)
    assert b == pytest.approx(-100 / 90)


def test_two_point_skips_clipped_pairs():
    import calibration as cal
    ref = np.array([0.0, 1.0, 5.0, 35.0, 40.0])
    code = np.array([0, 1, 400, 3500, cal.ADC_MAX])
    k, b, lo, hi = cal.two_point(ref, code)
    assert (ref[lo], ref[hi]) == (5.0, 35.0)
    with pytest.raises(ValueError):
        cal.two_point(np.array([0.0, 40.0]), np.array([0, cal.ADC_MAX]))


def test_calibration_synthetic_example(tmp_path):
    import calibration as cal
    consts, mc_rows, gain, offset = cal.example(images=tmp_path, results=tmp_path)
    assert (tmp_path / "calibration.png").exists()
    pairs = csv_rows(tmp_path / "calibration_synthetic_pairs.csv")
    assert pairs and all(r["source"] == "synthetic" for r in pairs)
    for c, g, o in zip(consts, gain, offset):
        # the line through the codes matches the board within the 12-bit steps
        assert c["k_per_code"] == pytest.approx(cal.LSB / g, rel=2e-3)
        assert c["b"] == pytest.approx(-o / g, abs=cal.K_NOMINAL)
        assert c["max_residual"] < cal.K_NOMINAL
    by = {(r["low_V"], r["high_V"]): r for r in mc_rows}
    assert by[(0.0, 40.0)]["share_low_point_lost"] == pytest.approx(0.49, abs=0.02)
    assert by[(2.0, 38.0)]["share_low_point_lost"] == 0.0
    assert by[(2.0, 38.0)]["error_p99_mV"] < 1e3 * cal.K_NOMINAL
    p99 = [by[p]["error_p99_mV"] for p in cal.POINT_CHOICES[1:]]
    assert p99 == sorted(p99)


def test_calibration_from_a_pairs_file(tmp_path):
    import calibration as cal
    assert cal.main(["--pairs", str(cal.TEMPLATE)]) == []
    path = tmp_path / "pairs.csv"
    rows = [
        {"board": "b1", "channel": "current", "reference": str(a), "unit": "A",
         "adc_code": str(round(a / cal.K_NOMINAL * 1.02 + 15)), "samples": "64",
         "source": "test", "note": ""}
        for a in (2, 10, 20, 30, 38)
    ]
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=cal.FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    with contextlib.redirect_stdout(io.StringIO()):
        consts = cal.main(["--pairs", str(path)])
    assert len(consts) == 1
    assert consts[0]["gain_vs_nominal_pct"] == pytest.approx(100 * (1 / 1.02 - 1), abs=0.05)
    assert consts[0]["max_residual"] < cal.K_NOMINAL
    assert (tmp_path / "pairs_constants.csv").exists()


def csv_rows(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


# buck_240w.py

def test_buck_240w(tmp_path):
    pytest.importorskip("control")
    import buck_240w as bk

    with contextlib.redirect_stdout(io.StringIO()):
        out = bk.main(images=tmp_path, results=tmp_path)
    assert (tmp_path / "buck-240w.png").exists()
    assert (tmp_path / "buck_240w.csv").exists()
    g = out["gains"]
    assert g["Kp_i"] == pytest.approx(0.0280, abs=1e-4)
    assert g["Kp_v"] == pytest.approx(8.545, abs=1e-3)
    # same sampled current loop margin as the three operating points, for the design bus voltage
    assert out["margins"][32.0][0] == pytest.approx(48.6, abs=0.2)
    assert out["margins"][26.0][0] > out["margins"][32.0][0] > out["margins"][36.0][0] > 45
    assert out["readme_margin"][0] == pytest.approx(-15.5, abs=0.2)
    by = {(r["vdc"], round(r["ripple_pp"], 2)): r for r in out["rows"]}
    assert bk.RIPPLE_60MF == pytest.approx(1.167, abs=1e-3)
    for r in out["rows"]:
        c, o = r["closed"], r["open"]
        rej = 20 * np.log10(c["vo_120_amp"] / c["vbus_120_amp"])
        # the switched simulation agrees with the averaged model at 120 Hz
        assert rej == pytest.approx(20 * np.log10(r["model"]), abs=0.5)
        # the loop reduces the 120 Hz ripple about 100 times against a fixed duty cycle
        assert o["vo_120_pp"] / c["vo_120_pp"] > 60
        assert not c["at_limit"]
        assert abs(c["vo_mean"] - bk.VO) < 0.005
        # 25% load step: dip of about 2% of Vo, back within 1% in about 1.6 ms
        assert -0.33 < c["up"][0] < -0.29 and 0.31 < c["down"][0] < 0.34
        assert 1.4 < c["up"][1] < 1.8 and 1.4 < c["down"][1] < 1.8
    nominal = by[(32.0, 1.17)]["closed"]
    assert nominal["vo_120_pp"] * 1e3 == pytest.approx(5.06, abs=0.05)
    assert nominal["iL_pp_max"] == pytest.approx(2.85, abs=0.02)
    assert nominal["vo_sw_pp_max"] * 1e3 == pytest.approx(2.62, abs=0.05)
    # inductor ripple of about 20% at the highest bus voltage, as in the sizing
    assert by[(36.0, 1.17)]["closed"]["iL_pp_max"] / bk.VO == pytest.approx(0.20, abs=0.005)
    # duty cycle range of the sizing, 0.43 to 0.60, plus the 120 Hz swing
    assert by[(36.0, 5.0)]["closed"]["d_min"] > 0.39
    assert by[(26.0, 5.0)]["closed"]["d_max"] < 0.67


# buck_240w_stress.py

def test_buck_240w_stress(tmp_path):
    pytest.importorskip("control")
    import buck_240w as bk
    import buck_240w_stress as st

    with contextlib.redirect_stdout(io.StringIO()):
        out = st.main(images=tmp_path, results=tmp_path)
    assert (tmp_path / "buck-240w-stress.png").exists()
    assert (tmp_path / "buck_240w_stress.csv").exists()
    rows = out["rows"]
    keys = ("duty", "il_peak_A", "il_rms_A", "hs_rms_A", "ls_rms_A", "cout_rms_total_A",
            "cbus_hf_rms_A", "bus_avg_A")
    for vin in bk.VBUS_RANGE:
        cf = [r for r in rows if r["case"] == "closed_form" and r["vbus_V"] == vin][0]
        ex = [r for r in rows if r["case"] == "exact" and r["vbus_V"] == vin][0]
        # the closed form agrees with the exact switched steady state
        for k in keys:
            assert ex[k] == pytest.approx(cf[k], rel=5e-3)
        # the switch currents add up to the inductor current
        assert cf["hs_rms_A"] ** 2 + cf["ls_rms_A"] ** 2 == pytest.approx(cf["il_rms_A"] ** 2, rel=1e-9)
        # the bus supplies the output power on average
        assert cf["bus_avg_A"] * vin == pytest.approx(bk.VO ** 2 / bk.R_LOAD, rel=1e-9)
    at36 = [r for r in rows if r["case"] == "closed_form" and r["vbus_V"] == 36.0][0]
    assert at36["il_ripple_pp_A"] / (bk.VO / bk.R_LOAD) == pytest.approx(st.RIPPLE_TARGET, abs=0.005)
    hs = max(r["hs_rms_A"] for r in rows if r["case"] == "closed_form")
    ls = max(r["ls_rms_A"] for r in rows if r["case"] == "closed_form")
    assert hs == pytest.approx(11.98, abs=0.01) and ls == pytest.approx(11.72, abs=0.01)
    # highest inductor current stays under the 22 A of the sizing, also with the load step
    peaks = [lp["peak_step"] for lp in out["loops"].values()]
    assert 20.4 < max(peaks) < st.I_SAT_MIN[0]
    worst_l = max(r["il_peak_A"] for r in rows if r["case"] in ("inductor_range", "load_0.8_ohm"))
    assert worst_l < st.I_SAT_MIN[0]
    # drain voltage with the harder bus ripple is about half of the 75 V rating
    assert max(vdc + st.RIPPLE_WORST / 2 for vdc in bk.VBUS_RANGE) / st.V_MOSFET < 0.52
