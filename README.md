# Buck Converter Design and Cascaded PI Control

Design and control of a 24 V buck converter that heats the steel tape of a fiber-optic cable, plus a voltage and current measurement board. Undergraduate research at UTFPR (2025 to 2026), supervised by Prof. Renata Oliveira de Sousa.

![Measurement board, top view rendered from the Gerber files](images/measurement-board-pcb-top.png)

## Overview

The research context is leak detection in dams with distributed fiber-optic temperature sensing: the cable is heated in a controlled way, and wet regions remove heat faster than dry ones. The corrugated steel tape inside an armored optical cable is used as the heating element, so the work starts by modeling it as a resistive load. A buck converter fed by a 24 V battery bank then delivers the heating power, regulated by a cascaded current and voltage PI controller.

What the repository holds: the load model, the converter design for the three operating points, the cascaded PI design with its simulations, the measurement board design down to the Gerber files and the sizing of a 240 W bench prototype. The converter and the measurement board were not tested on a bench. Everything in the follow-up study of December 2026, at the end of this page, is simulation or software only.

## Contents

- [Load and converter design](#load-and-converter-design), [control design](#control-design) and [switched simulation](#switched-simulation)
- [Measurement board](#measurement-board)
- [Next stage: 240 W bench prototype (sizing)](#next-stage-240-w-bench-prototype-sizing)
- [Follow-up study (December 2026)](#follow-up-study-december-2026): tests, digital control, protections, losses, board tolerances and calibration, 240 W simulation
- [Timeline](#timeline), [repository structure](#repository-structure) and [how to reproduce](#how-to-reproduce)

## Load and converter design

- Load: corrugated steel tape of the cable, modeled from its geometry and resistivity, about 1 Ω over 12 m at operating temperature
- Input: 24 V battery bank
- Three operating points: 1, 5 and 10 W/m, that is 12, 60 and 120 W
- Ripple limits: 5% on the inductor current, 1% on the output voltage
- Switching frequency: 20 kHz (12 and 60 W) and 50 kHz (120 W)

| Operating point | 1 W/m | 5 W/m | 10 W/m |
|---|---|---|---|
| Output power (W) | 12 | 60 | 120 |
| Output voltage (V) | 3.46 | 7.75 | 10.96 |
| Duty cycle | 0.144 | 0.323 | 0.456 |
| Switching frequency (kHz) | 20 | 20 | 50 |
| Inductor (µH) | 820 | 682 | 220 |
| Output capacitor (µF) | 220 | 220 | 71 |

## Control design

Cascaded control on the averaged model of the converter:

- **Inner current loop:** the duty-to-inductor-current plant is close to an integrator, Vin/(L s). A PI sets the crossover near one tenth of the switching frequency: 2 kHz at 20 kHz and 5 kHz at 50 kHz.
- **Outer voltage loop:** with the current loop closed, the plant seen by the voltage loop is close to a first-order system, 1/(C s + 1/R). A PI sets the crossover five times below the current loop (400 Hz for a 2 kHz current loop), and its zero cancels the RC pole.
- **Saturation:** the duty cycle is limited to its valid range and the integrators stop accumulating while it is saturated (anti-windup).

Worked example from the analytic design, with L = 220 µH, C = 470 µF, R = 1 Ω and a 2 kHz current-loop crossover (example values from the report, not one of the three operating points above):

| Loop | Kp | Ki |
|---|---|---|
| Current | 0.115 | 1445 |
| Voltage | 1.18 | 2510 |

Check of these gains on the linear averaged model (`analysis/verify_cascade.py`, without PWM, saturation or current limit):

| Result | Value |
|---|---|
| Current loop phase margin | 51.8° at 2.5 kHz |
| Voltage loop phase margin | 90° at 400 Hz |
| 0 to 12 V reference step | 0.04% overshoot, 1.5 ms settling time (2%) |

The MATLAB script `analysis/buck_cascade_design.m` repeats the analysis with gains tuned by `pidtune` (Bode, Nyquist, root locus, step and ramp responses, simulation with duty saturation). The plots below come from that script. Its `pidtune` gains are different from the analytic ones above, so its simulated step settles in about 0.1 s instead of 1.5 ms.

| Root locus, current loop | Root locus, voltage loop |
|---|---|
| ![Root locus of the current loop](images/root-locus-inner.jpg) | ![Root locus of the voltage loop](images/root-locus-outer.jpg) |

![Closed-loop step responses of the current and voltage loops](images/step-inner-outer.jpg)

![Time response to a voltage reference step: output voltage, inductor current, duty cycle and errors](images/time-response-step.jpg)

More plots: [Bode of the plants](images/bode-plants.jpg) and [response to a reference ramp](images/time-response-ramp.jpg).

## Switched simulation

The design above uses the averaged model. [`analysis/switching_simulation.py`](analysis/switching_simulation.py) switches the transistor at the real frequency, with a freewheeling diode, to check the ripple limits and the cascaded PI with the PWM in the loop (ideal switch and diode, no capacitor ESR).

| Operating point | Inductor current ripple | Output voltage ripple |
|---|---|---|
| 12 W (820 µH, 20 kHz) | 5.3% | 0.17% |
| 60 W (682 µH, 20 kHz) | 5.0% | 0.15% |
| 120 W (220 µH, 50 kHz) | 5.0% | 0.21% |

The voltage ripple stays well under the 1% limit at the three points. The current ripple meets the 5% limit at 60 and 120 W and is slightly above it at 12 W, because 820 µH is a little below the 857 µH that the ripple equation asks for at that point.

![Inductor current and output voltage in steady state](images/switching-ripple.png)

With the analytic gains of the worked example, the switched model gives the same reference step as the averaged one: 0.05% overshoot and 1.5 ms settling time. A load step from 1 Ω to 0.8 Ω makes the output dip 0.9 V and recover within 2% in 1.65 ms. The inductor ripple reaches the duty cycle through the proportional gain of the current loop (about ±0.07); sampling the current in sync with the PWM, as a digital controller would, removes it.

![Closed-loop switched simulation](images/switching-closed-loop.png)

## Measurement board

Board that measures the DC voltage and current at the converter load and sends both signals, isolated and scaled to 0 to 3 V, to the microcontroller. Designed in EasyEDA (revision 3.0).

- **Voltage channel:** 0 to 40 V. Resistive divider, galvanic isolation with an HCPL-7520 isolation amplifier, and an op-amp stage (TLV2471) that scales the output to 0 to 3 V.
- **Current channel:** 0 to 40 A. LA55-P Hall-effect closed-loop transducer with a 75 Ω burden resistor, and an op-amp stage that scales the output to 0 to 3 V.
- **Supplies:** HLK-PM05 and HLK-PM15 AC-DC modules fed from the mains input, protected by fuses and varistors and filtered by an input inductor, with separate supplies for the voltage and current channels and AMS1117 3.3 V regulators.
- **Output protection:** BAT54S diodes clamp both outputs to the 0 to 3.3 V range.
- **Board:** 140 x 100 mm, two layers, with 19 test pads on the signals and supplies and eight indicator LEDs.

Transfer functions, from the component values (`python analysis/measurement_board.py`):

| | Voltage channel | Current channel |
|---|---|---|
| Nominal output | 0.07465 V/V + 3.5 mV (40 V gives 2.99 V) | 0.075 V/A (40 A gives 3.00 V) |
| Scale after calibration | 3 V for 40 V | 3 V for 40 A |
| Input load | 2.613 MΩ, 0.61 mW at 40 V | 0.12 W in the burden resistor at 40 A |
| Output filter | 100 Ω and 39 nF, cutoff 40.8 kHz | same |
| Resolution with a 12-bit, 3.3 V ADC | 10.7 mV | 10.7 mA |

Both channels use the same scale, so the firmware rebuilds voltage, current and power with one constant: X = 40/3 · Vout and P = 1600/9 · Vout,V · Vout,I. The voltage channel needs a gain and zero calibration (its nominal gain is 0.47% low), and every 1 mV of output offset is 13.3 mV or 13.3 mA at the input.

The signal conditioning chain follows the GBOX voltage and current measurement boards of the GESEP group (Allan Fagner Cupertino, Dayane do Carmo Mendonça and William Caires Silva Amorim, 2021), adapted to the ranges and sensors of this project.

![Schematic of the measurement board](images/measurement-board-schematic.png)

| Top | Bottom |
|---|---|
| ![PCB top](images/measurement-board-pcb-top.png) | ![PCB bottom](images/measurement-board-pcb-bottom.png) |

## Next stage: 240 W bench prototype (sizing)

Sizing and a preliminary bill of materials for a mains-fed bench prototype (May 2026, not built):

- 1 Ω load at 240 W: 15.5 V and 15.5 A at the output.
- 127/220 V input with a series/parallel selector, 500 VA transformer with a 24 V secondary, 50 A bridge rectifier and a 60 mF DC bus (26 to 36 V, about 32 V nominal; 28 mF needed for 2.5 V of ripple at 120 Hz).
- Synchronous buck at 100 kHz with IRFB3077 MOSFETs (75 V): duty cycle from 0.43 to 0.60, 27 to 33 µH inductor for 20% current ripple (28.5 µH calculated), saturation current of at least 22 to 25 A, 2 x 680 µF low-ESR output capacitors.
- Input protection with a slow-blow fuse, MOV and NTC inrush limiter; the control loop is the next step.

## Follow-up study (December 2026)

The research period ended in July 2026. The sections below were added in December 2026, after the research period, as a follow-up study of the design. They are simulations, software tools and estimates only: none of them was tested on hardware, and the converter and the measurement board were not built or measured for them. The results of the research period above are unchanged.

| Study | Script | Main result (simulation only) |
|---|---|---|
| [Automated tests](#automated-tests-december-2026) | `tests/` | the scripts are rerun on every push and checked against the numbers of this README |
| [Capacitor ESR](#output-ripple-with-capacitor-esr-december-2026) | `analysis/esr_ripple.py` | the 1% output ripple limit is kept up to 236 to 252 mΩ of ESR |
| [Digital PI with one period of delay](#digital-pi-with-one-period-of-delay-december-2026) | `analysis/digital_pi.py` | the analytic gains become unstable when sampled (-15.5°); the digital rule gives 48.6° and 78° |
| [C implementation](#c-implementation-of-the-cascaded-pi-december-2026) | `firmware/pi_cascade.c` | same duty cycle as Python in double precision, within 2e-5 in float (PC tests only) |
| [Soft start and current limit](#soft-start-and-current-limit-december-2026) | `analysis/soft_start.py` | an 18 A limit holds the overload current and cuts the overshoot after it from 91.6% to 11.7% |
| [Gains for each operating point](#gains-for-each-operating-point-december-2026) | `analysis/gains_per_point.py` | same phase margins at 12, 60 and 120 W; gains of both rules in a table |
| [Battery sag and load steps](#battery-sag-and-load-steps-at-the-three-operating-points-december-2026) | `analysis/battery_sag.py` | a 24 to 21 V step dips the output by 1.6 to 2.5%; a 25% load step by about 14% |
| [Loss and efficiency estimate](#loss-and-efficiency-estimate-december-2026) | `analysis/losses.py` | 87% to 93% with a diode, 94.2% to 94.6% synchronous, with example device parameters |
| [Voltage channel in ngspice](#voltage-channel-output-stage-in-ngspice-december-2026) | `hardware/measurement-board/sim/` | -3 dB at 40.7 kHz, within 1 LSB 33.1 µs after a full scale step |
| [Voltage channel tolerances](#tolerances-of-the-voltage-channel-monte-carlo-december-2026) | `analysis/tolerance_mc.py` | 3.0% gain spread, mostly from the HCPL-7520, so the board needs a calibration |
| [Two-point calibration](#two-point-calibration-from-measured-pairs-december-2026) | `analysis/calibration.py` | tool and template for the bench; with points at 2 and 38 V the constants are within 6.2 mV (synthetic data) |
| [240 W buck with bus ripple](#240-w-synchronous-buck-at-100-khz-with-bus-ripple-december-2026) | `analysis/buck_240w.py` | the loop brings 1.17 V of 120 Hz bus ripple down to 5.1 mV at the output at 32 V |
| [Current stresses of the 240 W buck](#current-stresses-of-the-240-w-buck-december-2026) | `analysis/buck_240w_stress.py` | highest inductor current 21.0 A in the cases simulated, under the 22 A saturation current of the sizing |

### Automated tests (December 2026)

Added in December 2026, after the research period, as a follow-up. These are software tests of the simulation scripts only; the converter and the measurement board were not tested on a bench. [`tests/test_analysis.py`](tests/test_analysis.py) runs `verify_cascade.py`, `measurement_board.py` and `switching_simulation.py` and checks that they still give the numbers quoted in this README (phase margins, step response, ripple at the three operating points, load step, board gains and filter cutoff). The GitHub Actions workflow in [`.github/workflows/tests.yml`](.github/workflows/tests.yml) runs them on every push. The tests write their figures to a temporary folder, so `images/` is left unchanged.

### Output ripple with capacitor ESR (December 2026)

Added in December 2026, after the research period, as a follow-up. Simulation only, not tested on hardware. The switched simulation above uses an ideal output capacitor. [`analysis/esr_ripple.py`](analysis/esr_ripple.py) adds an equivalent series resistance (ESR) in series with the capacitor and finds the periodic steady state of the switched converter exactly, with matrix exponentials of the on and off states, at the three operating points of the design table (open loop, nominal duty cycle, 24 V input). The ESR values are a sweep, not the data of a specific capacitor.

| Capacitor ESR | 12 W (220 µF, 20 kHz) | 60 W (220 µF, 20 kHz) | 120 W (71 µF, 50 kHz) |
|---|---|---|---|
| 0 | 0.15% | 0.14% | 0.17% |
| 10 mΩ | 0.16% | 0.14% | 0.18% |
| 25 mΩ | 0.20% | 0.17% | 0.19% |
| 50 mΩ | 0.28% | 0.25% | 0.25% |
| 100 mΩ | 0.48% | 0.45% | 0.46% |
| 200 mΩ | 0.87% | 0.83% | 0.83% |
| 300 mΩ | 1.21% | 1.15% | 1.15% |
| ESR that reaches the 1% limit | 236 mΩ | 251 mΩ | 252 mΩ |

Output voltage ripple, peak to peak, in % of the output voltage. Above a few tens of milliohms the ESR term dominates: the ripple becomes the inductor current ripple times the ESR, and the capacitance matters less. All three points keep the 1% limit up to about 240 mΩ of ESR, so the limit sets a maximum ESR for the capacitor choice more than a minimum capacitance. With zero ESR the exact steady state gives 0.15, 0.14 and 0.17%. The fixed-step simulation above gives slightly higher values (0.17, 0.15 and 0.21%) because of its integration step; with 2000 steps per period instead of 400 it also gives 0.17% at 120 W. The inductor current always stays above zero, so the converter is in continuous conduction at every point of the table. A test in [`tests/test_analysis.py`](tests/test_analysis.py) checks these values.

![Output voltage ripple against capacitor ESR](images/esr-ripple.png)

### Digital PI with one period of delay (December 2026)

Added in December 2026, after the research period, as a follow-up. Simulation only, not tested on hardware. The controllers above run in continuous time. A microcontroller would sample the current and the voltage once per switching period and apply the new duty cycle one period later. [`analysis/digital_pi.py`](analysis/digital_pi.py) models that controller on the switched converter of the worked example (L = 220 µH, C = 470 µF, R = 1 Ω, 20 kHz): both PIs discretized with the Tustin rule at T = 50 µs, center-aligned PWM with iL and vo sampled at the start of each period (the middle of the off time, where the inductor current crosses its average), the duty cycle applied in the next period, and the same saturation and anti-windup as the continuous controller. The phase margins come from the averaged model discretized with zero-order hold plus one period of delay.

| Case | Current loop phase margin | Voltage loop phase margin | 0 to 12 V step | Load step 1 to 0.8 Ω | Duty cycle ripple (peak to peak) |
|---|---|---|---|---|---|
| Continuous PI, analytic gains | 51.8° at 2.5 kHz | 90° at 400 Hz | 0.05% overshoot, 1.5 ms | 0.90 V dip, 1.65 ms | 0.16 |
| Digital PI, analytic gains | -15.5° at 2.6 kHz | 88° at 400 Hz | unstable: limit cycle at about 2.5 kHz, duty cycle at a limit 44% of the time | | |
| Continuous PI, digital gains | 76.3° at 1.0 kHz | 90° at 200 Hz | 3.4% overshoot, 5.1 ms | 1.16 V dip, 3.15 ms | 0.08 |
| Digital PI, digital gains | 48.6° at 1.0 kHz | 78° at 160 Hz | 2.9% overshoot, 4.8 ms | 1.14 V dip, 3.2 ms | 0 within each period |

Settling and recovery times are to within 2% of 12 V, from the average over each switching period. The duty cycle ripple is the largest peak to peak change of the duty command inside one switching period, in steady state before the load step.

What the simulation shows:

- **The analytic gains do not survive the delay.** The sample and hold and the one period of delay add a lag of about 1.5 periods, 67° at 2.5 kHz, which is more than the 51.8° of margin of the continuous current loop. The digital loop is unstable and ends in a limit cycle against the duty cycle limits. The lower left plot of the figure shows the current loop phase margin against the design crossover: with the PI zero at the crossover, as in the analytic design, the digital loop stays below 45° over the whole sweep (43° at 250 Hz) and becomes unstable above about 1.5 kHz.
- **Digital gains.** The same rule, with the current loop crossover lowered to 1 kHz (fsw / 20) and the PI zero moved to a quarter of the crossover, gives Kp_i = 0.0576, Ki_i = 90.5, Kp_v = 0.591 and Ki_v = 1257, with 48.6° and 78° of phase margin. The response is slower than with the analytic gains (4.8 ms instead of 1.5 ms) because the loops are slower, and the continuous PI with these gains behaves almost the same, so the slowdown comes from the lower crossover, not from the sampling.
- **The ripple leaves the duty cycle.** In the continuous controller the inductor current ripple goes straight into the duty command through Kp_i (0.16 peak to peak with the analytic gains, 0.08 with the digital gains). The sampled controller reads the current at the same point of every period, so in steady state it sees a constant value and the duty cycle is constant within each period. The remaining change from one period to the next, 0.003, is below the duty cycle resolution of the simulation (0.005 with 400 time steps per period and two PWM edges) and goes down to 0.0007 with 1600 steps, so it comes from that quantization.
- **Voltage offset.** The output voltage is sampled at its peak of the switching ripple, so its average settles about 9 mV below the 12 V reference, half of the ripple.

![Digital cascaded PI compared with the continuous one](images/digital-pi.png)

A test in [`tests/test_analysis.py`](tests/test_analysis.py) checks the margins, the instability with the analytic gains and the step and duty cycle values of the table.

### C implementation of the cascaded PI (December 2026)

Added in December 2026, after the research period, as a follow-up. Simulation and PC tests only: this code was not run on a microcontroller or on the converter. [`firmware/pi_cascade.c`](firmware/pi_cascade.c) and [`firmware/pi_cascade.h`](firmware/pi_cascade.h) implement in C the digital controller of the previous section: voltage PI that gives the current reference, current PI that gives the duty cycle, both with Tustin integrators at one switching period, duty cycle limited to 0 to 0.95, and anti-windup by conditional integration (when the duty cycle is at a limit, neither integrator moves in that step). The interrupt routine of the PWM would call `pi_cascade_step()` once per period with the samples of vo and iL and load the result for the next period. The code uses `float` by default, as on a microcontroller with a single precision FPU, and builds with `-DPI_REAL=double` for the comparison with Python. It has no hardware access, so the ADC scaling and the PWM register writes are left to the target project.

[`tests/test_pi_cascade.c`](tests/test_pi_cascade.c) is compiled with gcc on the PC. Without arguments it runs unit checks: the first two steps against values written by hand from the Tustin formula, the upper and lower duty limits, integrators held while saturated, no windup when the error comes back, and reset. [`tests/test_firmware.py`](tests/test_firmware.py) runs the switched simulation of `digital_pi.py` (0 to 12 V step and load step, 519 switching periods), writes the samples the Python controller received in each period and the duty cycle it computed, and replays them through the C controller:

| Gains | Periods at a duty limit | Largest difference, double | Largest difference, float |
|---|---|---|---|
| Digital gains (stable) | 0 of 519 | 0 | 1.0e-6 |
| Analytic gains (unstable limit cycle) | 220 of 519 | 0 | 1.8e-5 |

In double precision the C and Python controllers give the same duty cycle in every period. The unstable case is included because it spends 42% of the periods at a limit, which exercises the anti-windup path. In single precision the difference stays below 2e-5, far below the duty cycle resolution of a typical PWM timer (about 1e-3 for a 1000 count period). The GitHub Actions workflow runs these tests with gcc on every push.

```
pytest tests/test_firmware.py      # builds with gcc in float and double, unit checks and replay

gcc -std=c99 -Wall -Wextra -O2 -Ifirmware firmware/pi_cascade.c tests/test_pi_cascade.c -lm -o test_pi_cascade
./test_pi_cascade                  # unit checks only
```

### Soft start and current limit (December 2026)

Added in December 2026, after the research period, as a follow-up. Simulation only, not tested on hardware. [`analysis/soft_start.py`](analysis/soft_start.py) adds two protections to the digital cascaded PI of the previous sections (Tustin, sampled at 20 kHz, one period of delay, digital gains) on the switched converter of the worked example (L = 220 µH, C = 470 µF, R = 1 Ω, 24 V input):

- **Soft start:** the voltage reference rises from 0 to 12 V along a linear ramp instead of a step.
- **Current limit:** the current reference that the voltage PI gives to the current loop is clamped to 18 A, 1.5 times the 12 A of the nominal point. While it is clamped, the voltage loop integrator is held, the same conditional integration that the controller already uses at the duty cycle limits.

Test sequence: start at 1 ms, load 1 to 0.8 Ω at 20 ms (the load step of the previous sections), overload to 0.25 Ω from 30 to 35 ms, then back to 1 Ω.

| Case | Start up: peak iL | Start up: overshoot, settling (2%) | Overload: peak iL | Overload: average iL, vo | After the overload: overshoot |
|---|---|---|---|---|---|
| Step, no current limit | 13.1 A | 2.9%, 4.9 ms | 41.2 A | 38.0 A, 9.5 V (still rising) | 91.6% |
| Step, limit 18 A | 13.1 A | 2.9%, 4.9 ms | 23.2 A | 18.0 A, 4.5 V | 11.7% |
| 5 ms ramp, no current limit | 12.9 A | 1.4%, 6.2 ms | 41.2 A | 38.0 A, 9.5 V (still rising) | 91.6% |
| 5 ms ramp, limit 18 A | 12.9 A | 1.4%, 6.2 ms | 23.2 A | 18.0 A, 4.5 V | 11.7% |

Peak iL includes the switching ripple. The overload averages are over the last 2 ms of the overload; settling is measured from the start of the reference, and the overshoot after the overload from the period averages of vo once the load is back at 1 Ω.

What the simulation shows:

- **Start up.** With the digital gains the loops are slow enough that a 12 V step into 1 Ω already starts gently: the inductor current peaks at 13.1 A, 1.1 A above its final value, and never reaches the limit. A ramp mainly lowers the voltage overshoot, from 2.9% with a step to 1.4% with 5 ms and 0.5% with 12 ms, at the cost of a longer start (12.8 ms with the 12 ms ramp). The peak current only goes from 13.1 to 12.8 A.
- **Overload without a limit.** On 0.25 Ω the voltage PI keeps asking for more current, and the inductor current climbs to 41 A in 5 ms while the output is still below 12 V. Its integrator then holds a current reference that is far too high for the 1 Ω load, and the output goes up to about 23 V (91.6% overshoot), close to the 0.95 x 24 V that the duty cycle limit allows.
- **Overload with the limit.** The average current settles at 18 A and the output at 18 A x 0.25 Ω = 4.5 V. The current goes up to 23.2 A in the first periods, because the current loop needs about 1.7 ms to bring the average current within 0.5 A of the clamped reference, so the power stage should be rated for that peak, not only for the limit. With the voltage integrator held during the overload, the overshoot when the load comes back falls from 91.6% to 11.7%.
- The limit acts on the current reference, not cycle by cycle on the switch current, so it protects against overloads that last longer than the current loop response, not against a short circuit within one switching period.

![Soft start and current limit with the digital cascaded PI](images/soft-start.png)

A test in [`tests/test_analysis.py`](tests/test_analysis.py) checks the values of the table and the effect of the ramp length.

### Gains for each operating point (December 2026)

Added in December 2026, after the research period, as a follow-up. Simulation only, not tested on hardware. The worked example of the control design uses L = 220 µH and C = 470 µF, which is not one of the three operating points. [`analysis/gains_per_point.py`](analysis/gains_per_point.py) applies the same rule to the 12, 60 and 120 W points, with the inductor, capacitor and switching frequency of the design table, a 24 V input and the load R = Vo²/P (0.998, 1.001 and 1.001 Ω):

- current loop: crossover fc_i = fsw / 10, Kp_i = 2π fc_i L / Vin, PI zero at fc_i (Ki_i = 2π fc_i Kp_i);
- voltage loop: crossover fc_v = fc_i / 5, Kp_v = 2π fc_v C, PI zero on the RC pole (Ki_v = Kp_v / (R C)).

The script also gives the gains of the rule used for the digital controller in the section on the digital PI (fc_i = fsw / 20, PI zero at fc_i / 4, same voltage loop rule). For the worked example it gives Kp_i = 0.1152, Ki_i = 1448, Kp_v = 1.181 and Ki_v = 2513, the gains of the README table before rounding. Each set is checked with the phase margins of the continuous loops, as in `verify_cascade.py`, with the phase margins of the sampled loops with one period of delay, as in `digital_pi.py`, and with a 0 to Vo reference step on the averaged model with the continuous PIs (linear, without PWM or duty cycle limits).

**README rule (fc_i = fsw / 10, PI zero at fc_i):**

| Operating point | fc_i, fc_v | Kp_i | Ki_i | Kp_v | Ki_v | Phase margins, continuous | Current loop margin, sampled with one period of delay | 0 to Vo step: settling (2%), duty cycle range |
|---|---|---|---|---|---|---|---|---|
| 12 W (820 µH, 220 µF, 20 kHz) | 2 kHz, 400 Hz | 0.4294 | 5395 | 0.5529 | 2519 | 51.8°, 90° | -15.5° (unstable) | 1.56 ms, -0.04 to 0.87 |
| 60 W (682 µH, 220 µF, 20 kHz) | 2 kHz, 400 Hz | 0.3571 | 4487 | 0.5529 | 2511 | 51.8°, 90° | -15.5° (unstable) | 1.55 ms, -0.05 to 1.62 |
| 120 W (220 µH, 71 µF, 50 kHz) | 5 kHz, 1 kHz | 0.2880 | 9047 | 0.4461 | 6277 | 51.8°, 90° | -15.5° (unstable) | 0.62 ms, 0.12 to 1.53 |

**Digital rule (fc_i = fsw / 20, PI zero at fc_i / 4):**

| Operating point | fc_i, fc_v | Kp_i | Ki_i | Kp_v | Ki_v | Phase margins, continuous | Phase margins, sampled with one period of delay | 0 to Vo step: overshoot, settling (2%), duty cycle range |
|---|---|---|---|---|---|---|---|---|
| 12 W | 1 kHz, 200 Hz | 0.2147 | 337.2 | 0.2765 | 1260 | 76.3°, 90° | 48.6°, 81.6° | 0%, 2.73 ms, 0.13 to 0.21 |
| 60 W | 1 kHz, 200 Hz | 0.1785 | 280.5 | 0.2765 | 1255 | 76.3°, 90° | 48.6°, 81.0° | 0.06%, 2.63 ms, 0.27 to 0.38 |
| 120 W | 2.5 kHz, 500 Hz | 0.1440 | 565.4 | 0.2231 | 3138 | 76.3°, 90° | 48.6°, 79.7° | 0.25%, 1.00 ms, 0.35 to 0.46 |

What the calculation shows:

- **Same margins at every point.** The rule places the crossovers relative to L, C and fsw, so the current loop always has 51.8° (README rule) or 76.3° (digital rule) and the voltage loop 90°, whatever the operating point. Only the gains change: Kp_i follows L, Kp_v follows C, and the 120 W point is 2.5 times faster because it switches at 50 kHz.
- **The sampled loop sets the same limit at all points.** The sample and hold and the one period of delay cost the same phase at fsw / 10 for 20 and 50 kHz, so the README rule gives -15.5° on the sampled current loop at all three points, as in the worked example; the voltage loop margin is then not defined. With the digital rule the current loop keeps 48.6° at every point and the voltage loop 80 to 82°.
- **The README rule asks for more duty cycle than the converter has.** On a 0 to Vo step the proportional gains of the README rule ask for a duty cycle of 1.62 at 60 W and 1.53 at 120 W, so the 0.95 limit and the anti-windup would act during the start and the linear settling times of 1.6 and 0.6 ms would not be reached; at 12 and 60 W the duty cycle also goes briefly below 0. With the digital rule the duty cycle stays between 0.13 and 0.46 at all points, inside the limits, so the linear step is representative.
- These are steps on the averaged model, without PWM, current limit or battery variation. The switched simulation of these gains with the battery voltage and load changes is a later step (see the next section).

![Reference step at the three operating points with the README rule](images/gains-per-point.png)

The gains of both rules and the margins are also written to [`analysis/results/gains_per_point.csv`](analysis/results/gains_per_point.csv). A test in [`tests/test_analysis.py`](tests/test_analysis.py) checks the gains, the margins, the worked example and the duty cycle values of the tables.

### Battery sag and load steps at the three operating points (December 2026)

Added in December 2026, after the research period, as a follow-up. Simulation only, not tested on hardware. [`analysis/battery_sag.py`](analysis/battery_sag.py) runs the digital cascaded PI (Tustin, sampled once per switching period, duty cycle applied in the next period, duty cycle limited to 0 to 0.95 with conditional integration) on the switched converter of each operating point of the design table, with the gains of the digital rule of the previous section, designed for 24 V. Each run starts in steady state at 24 V:

- at 5 ms the battery voltage drops from 24 V to 21 V in one step, the worst case of a sag (a real battery bank sags more slowly);
- at 15 ms the load steps from R to 0.8 R (25% more power), still at 21 V;
- at 25 ms the load goes back to R.

The two load steps are also run with the input held at 24 V, for comparison. Deviations are the largest difference between the output voltage, averaged over each switching period, and the reference; the settling time is how long that average stays outside the 2% band.

| Operating point | Current loop margin, sampled, 24 V / 21 V | 24 to 21 V step: largest deviation, time outside 2% | Duty cycle at 24 V and 21 V | R to 0.8 R at 21 V | 0.8 R back to R at 21 V |
|---|---|---|---|---|---|
| 12 W (3.46 V) | 48.6° at 1.03 kHz / 50.2° at 0.91 kHz | -54 mV (-1.6%), 0 ms | 0.145, 0.165 | -0.50 V (-14.4%), 2.6 ms | +0.56 V (+16.3%), 2.4 ms |
| 60 W (7.75 V) | 48.6° at 1.03 kHz / 50.2° at 0.91 kHz | -150 mV (-1.9%), 0 ms | 0.322, 0.370 | -1.10 V (-14.2%), 2.7 ms | +1.24 V (+16.1%), 2.4 ms |
| 120 W (10.96 V) | 48.6° at 2.58 kHz / 50.2° at 2.28 kHz | -275 mV (-2.5%), 0.2 ms | 0.456, 0.521 | -1.60 V (-14.6%), 1.0 ms | +1.82 V (+16.6%), 0.9 ms |

What the simulation shows:

- **The battery sag is absorbed by the current loop.** A 3 V step on the input changes the slope of the inductor current, and the current loop corrects it within a few periods: the output dips by 1.6 to 2.5% and its average settles within 10 mV of the reference a few milliseconds later. The duty cycle moves from Vo / 24 V to Vo / 21 V (0.165, 0.370 and 0.521) and stays far from the 0.95 limit, so the converter keeps its full range down to 21 V.
- **The loops stay stable with less input voltage.** The current loop gain is proportional to the battery voltage, so at 21 V its crossover falls by about 12% and the sampled phase margin rises from 48.6° to 50.2° at all three points; the voltage loop margin goes from 80 to 82° down to 78 to 80°. The gains designed for 24 V can stay as they are between 21 and 24 V.
- **The load steps are the larger disturbance.** With the current loop closed the converter behaves like a current source, so a 25% load step first moves the output by close to 20%; the voltage loop at fsw / 100 brings it back. The dip is about 14% and the overshoot when the load goes back about 16% at every point, and the 120 W point recovers about 2.5 times faster (1.0 ms instead of 2.6 ms) because its loops follow its 50 kHz switching frequency. At 21 V the load steps give almost the same result as at 24 V (within 0.2% of Vo). If a smaller dip is needed, the voltage loop crossover or the output capacitance would have to go up; this simulation keeps the values of the design table.
- No current limit and no soft start are used here, and the battery is an ideal source that steps between two voltages, without internal resistance.

![Output voltage, inductor current and duty cycle at the three operating points with the battery sag and the load steps](images/battery-sag.png)

The deviations and settling times of every event are written to [`analysis/results/battery_sag.csv`](analysis/results/battery_sag.csv). A test in [`tests/test_analysis.py`](tests/test_analysis.py) checks the values of the table.

### Loss and efficiency estimate (December 2026)

Added in December 2026, after the research period, as a follow-up. This is an estimate only: simulation only, not tested on hardware, nothing here was measured. The design table fixes the inductor, the capacitor and the switching frequency of each point, but not the semiconductors, so [`analysis/losses.py`](analysis/losses.py) uses **example device parameters** chosen for this estimate, of the order of a 60 V class MOSFET, a Schottky diode and a power inductor. They are not the data of a specific part:

| Example parameter | Value |
|---|---|
| MOSFET on resistance (hot), rise and fall times, output capacitance, gate charge at 12 V | 25 mΩ, 25 ns and 25 ns, 250 pF, 35 nC |
| Schottky diode: threshold voltage, slope resistance, junction capacitance | 0.40 V, 15 mΩ, 400 pF |
| Inductor winding resistance (DCR), output capacitor ESR | 30 mΩ, 50 mΩ |
| Synchronous version: dead time at each edge, body diode voltage | 100 ns, 0.8 V |

The losses are those of the converter of the switched simulation (high side switch and freewheeling diode) in continuous conduction, with the triangular inductor current of each point (Io = Vo / R and the ripple of the design table): switch conduction Rds_on D (Io² + ΔI²/12), switch transitions Vin/2 (I_valley t_r + I_peak t_f) fsw, charge of the switch and diode capacitances (Coss + Cj) Vin²/2 fsw, gate drive Qg Vgs fsw, diode conduction (1 - D)(Vf0 Io + Rd I_rms²), inductor copper DCR I_rms² and capacitor ESR ΔI²/12. Core loss is left out (the flux swing at 5% current ripple is small), and so is the reverse recovery (Schottky diode). The same estimate is also given for a synchronous version, with a second identical MOSFET in place of the diode. The duty cycle includes the conduction drops of the averaged model, Vo = D (Vin - Rds_on Io) - (1 - D)(Vf0 + Rd Io) - DCR Io. As a check, the RMS currents of the switch and the diode from the formulas agree with the exact periodic steady state of the switched converter of `esr_ripple.py` at the three points.

| Operating point | Duty cycle with the drops (ideal) | Switch | Diode | Inductor copper | Other | Total loss | Efficiency | Synchronous version: loss, efficiency |
|---|---|---|---|---|---|---|---|---|
| 12 W (3.47 A) | 0.165 (0.144) | 0.09 W | 1.31 W | 0.36 W | 0.01 W | 1.77 W | 87.1% | 0.73 W, 94.2% |
| 60 W (7.74 A) | 0.349 (0.323) | 0.62 W | 2.60 W | 1.80 W | 0.01 W | 5.03 W | 92.3% | 3.43 W, 94.6% |
| 120 W (10.95 A) | 0.488 (0.456) | 1.79 W | 3.16 W | 3.60 W | 0.03 W | 8.58 W | 93.3% | 7.03 W, 94.5% |

"Switch" is conduction plus transitions, "Other" is the node capacitance, gate drive and capacitor ESR. Efficiency for a sweep of one example value at a time (12, 60 and 120 W):

| Value changed | Efficiency |
|---|---|
| Rds_on 10 / 25 / 50 mΩ | 87.3, 92.7, 94.0% / 87.1, 92.3, 93.3% / 86.8, 91.5, 92.3% |
| Diode threshold 0.30 / 0.40 / 0.55 / 0.70 V | 89.0, 93.0, 93.7% / 87.1, 92.3, 93.3% / 84.5, 91.2, 92.7% / 82.1, 90.2, 92.1% |
| DCR 10 / 30 / 60 mΩ | 88.6, 94.0, 95.1% / 87.1, 92.3, 93.3% / 84.9, 89.8, 90.8% |

What the estimate shows:

- **The diode sets the efficiency at low power.** At 12 W the output is only 3.46 V and the diode carries the current for 84% of the period, so a 0.4 V drop is a large fraction of the output: the diode is 1.31 W of the 1.77 W lost, and the efficiency goes from 89% to 82% when the threshold goes from 0.3 to 0.7 V. A synchronous rectifier with the same example MOSFET would cut the loss at 12 W by more than half (94.2% instead of 87.1%).
- **The inductor winding matters most at 120 W.** At 11 A the 30 mΩ example DCR is 3.6 W, the largest single loss, so the inductor choice for the 120 W point counts as much as the semiconductors. Switching losses stay small at these currents and voltages (under 0.35 W even at 50 kHz).
- **The duty cycle has to cover the drops.** With the drops the duty cycle is 0.02 to 0.03 above Vo / Vin, still far from the 0.95 limit; the integrator of the current loop supplies this offset, so the regulated output voltage, and the heating power in the tape, do not change. The battery supplies the losses on top, about 0.07 to 0.36 A more at 24 V.
- With these example values the estimate is between 87% and 93% with the diode and 94.2% to 94.6% with synchronous rectification. The sweeps show that the numbers move by a few percent with the parts, so this is an order of magnitude for the design, not a prediction of a built converter.

![Loss of each part at the three operating points with a diode and with synchronous rectification, and efficiency against the diode threshold voltage](images/losses.png)

The loss of every part and the efficiency of both versions are written to [`analysis/results/losses.csv`](analysis/results/losses.csv). A test in [`tests/test_analysis.py`](tests/test_analysis.py) checks the values of the tables and the RMS check.

### Voltage channel output stage in ngspice (December 2026)

Added in December 2026, after the research period, as a follow-up. Simulation only, not tested on hardware: the measurement board was not built or measured. [`hardware/measurement-board/sim/voltage_channel.cir`](hardware/measurement-board/sim/voltage_channel.cir) is an ngspice netlist of the output stage of the voltage channel with the values of the schematic: the TLV2471 offset and gain stage (R4 = 10 kΩ, R5 = 66.5 kΩ, R6 = 49.9 kΩ, R7 = 38.3 kΩ, reference 5 V) and the R8 = 100 Ω, C18 = 39 nF output filter. The divider and the HCPL-7520 are ideal here: the isolation amplifier is a behavioral source with the gain and offset of `analysis/measurement_board.py` and without its own bandwidth, so the result is the response of the output stage, not of the whole channel. The BAT54S clamps are left out because they do not conduct while the output stays between 0 and 3 V, and the output drives no load (the ADC input is not modelled).

The TLV2471 is a single pole model with the gain bandwidth (2.8 MHz), slew rate (1.5 V/µs) and rail to rail output of the [TI product page](https://www.ti.com/product/TLV2471), supplied from 0 and 5 V. The open loop gain is not given there, so 100 dB is an assumption of the model. [`run_voltage_channel.py`](hardware/measurement-board/sim/run_voltage_channel.py) runs the netlist, compares it with the formulas and draws the figure.

| Result | ngspice | Formula or RC filter alone |
|---|---|---|
| DC gain and offset | 0.074649 V/V, 3.54 mV | 0.074650 V/V, 3.54 mV |
| Output at 40 V | 2.990 V | 2.99 V |
| Step 0 to 40 V: rise time 10 to 90% | 8.7 µs | 8.6 µs (2.2 RC, RC = 3.9 µs) |
| Step 0 to 40 V: time to stay within 1 LSB (0.81 mV) | 33.1 µs, same for the step down | 32.0 µs |
| Overshoot | none | none |
| -3 dB bandwidth at V_out | 40.7 kHz | 40.8 kHz |
| -3 dB bandwidth of the op amp stage alone | 1.58 MHz | 2.8 MHz / (1 + R7/R6) = 1.58 MHz |

What the simulation shows:

- **The filter sets the bandwidth.** The op amp stage has a noise gain of 1 + R7/R6 = 1.77, so its closed loop bandwidth is 1.58 MHz, almost 40 times above the output filter. The -3 dB point of the channel output is 40.7 kHz, 0.3% below the 40.8 kHz of the RC filter alone.
- **The op amp slews, but it does not matter here.** On a full scale step the op amp output rises at its 1.5 V/µs slew rate for about 2 µs, faster than the filter can follow (time constant 3.9 µs). The step at V_out is close to the ideal RC response, about 0.1 µs later, and stays within one ADC step after 33 µs.
- **DC.** The simulated transfer function agrees with `measurement_board.py` to 0.001% in gain; the largest difference over 0 to 40 V is 53 µV, from the assumed finite open loop gain, far below one ADC step (0.81 mV).
- The HCPL-7520 bandwidth, the resistor tolerances and the noise are not part of this model, so this is a check of the output stage design, not a prediction of the measured response.

![Step response, frequency response and DC error of the voltage channel output stage](images/voltage-channel-sim.png)

```
python hardware/measurement-board/sim/run_voltage_channel.py   # needs ngspice, writes images/voltage-channel-sim.png
```

A test in [`tests/test_analysis.py`](tests/test_analysis.py) runs the netlist and checks the values of the table. The GitHub Actions workflow installs ngspice for it.

### Tolerances of the voltage channel, Monte Carlo (December 2026)

Added in December 2026, after the research period, as a follow-up. Simulation only, not tested on hardware: the measurement board was not built or measured, so these are simulated boards, not a spread of real ones. [`analysis/tolerance_mc.py`](analysis/tolerance_mc.py) draws 100,000 boards with random component values and computes the gain and offset of the voltage channel of each one with the formulas of `measurement_board.py` (divider R1 to R3, HCPL-7520, offset and gain stage R4 to R7 with the 5 V reference). Each value is drawn uniformly between its limits:

| Component | Tolerance used | Source |
|---|---|---|
| R1 to R7 | 1% | resistor tolerance assumed for the board |
| HCPL-7520 gain, VREF / 0.512 V/V | 5% | gain tolerance at 25 °C, Broadcom (Avago) HCPL-7520 data sheet, [AV02-0956EN](https://docs.broadcom.com/doc/AV02-0956EN) |
| HCPL-7520 input offset voltage | -6 mV to 6 mV | input offset voltage V_OS, same data sheet |

The 5 V reference is taken as exact. The temperature drift (up to 300 ppm/°C for the HCPL-7520 gain in the same data sheet), the nonlinearity of the isolation amplifier (up to 0.55% in the data sheet) and the op amp errors are not part of this model.

| Tolerances included | Gain spread (std, range) | Output offset (std, range) | Reading error at 40 V, 99% of boards |
|---|---|---|---|
| All | 3.0%, -7.2% to +7.4% | 55 mV, -136 to +138 mV | 3.07 V |
| Resistors only | 0.80%, -2.6% to +2.7% | 18 mV, -49 to +54 mV | 0.82 V |
| HCPL-7520 gain only | 2.9%, -5.0% to +5.0% | none | 2.09 V |
| HCPL-7520 offset only | none | 52 mV, -87 to +94 mV | 1.31 V |

The reading error is the error of the firmware formula X = 40/3 · Vout when the nominal scale is used without calibration.

![Gain and offset of 100,000 simulated boards and the error of the reading before calibration](images/tolerance-mc.png)

What the Monte Carlo shows, and why the board needs a calibration:

- **The gain is set by the HCPL-7520.** Its 5% gain tolerance is most of the 3.0% standard deviation of the channel gain; the seven 1% resistors together give 0.8%. Before calibration the reading at 40 V can be off by up to 3 V for 1 board in 100, so the nominal 0.47% gain error of the design is small next to the part tolerances.
- **The offset comes from a difference of two large terms.** The stage subtracts R7/R6 · VREF (3.8 V) from about 3.8 V, so 1% resistors alone move the output offset by 18 mV (standard deviation), and the 6 mV input offset of the HCPL-7520, multiplied by the 15 V/V from its input to the output, adds 52 mV. Since 1 mV at the output is 13.3 mV at the input, this is an error of up to 1.5 V at 0 V for 1 board in 100.
- **About half of the boards would have a negative offset.** The op amp output stops at its 0 V rail, so on those boards the lowest voltages read 0 and are lost: below 1.39 V for 1 board in 100 (1.76 V at worst). A two-point calibration fixes the gain and the offset, but it cannot bring back what is clipped at 0 V, so the zero would have to be shifted up by design and taken out by the calibration. Covering every simulated board needs about 140 mV more at the output, which would push the highest boards above 3.3 V at 40 V, so the gain would have to come down a little as well. This was not changed on the board.
- **The top of the range stays inside the ADC.** No simulated board goes above 3.3 V at 40 V (highest 3.28 V), so a gain calibration only needs to scale down, never to recover a clipped signal.
- In this linear model a calibration with two known voltages per board removes the gain and offset errors completely; what is left on a real board would be the nonlinearity, the drift and the noise, which are not modelled here. This is the reason for the gain and zero calibration already listed in the measurement board section.

The results of every case are written to [`analysis/results/tolerance_mc.csv`](analysis/results/tolerance_mc.csv), and a test in [`tests/test_analysis.py`](tests/test_analysis.py) checks the values of the table.

```
python analysis/tolerance_mc.py   # 100,000 simulated boards, CSV and figure (about 1 s)
```

### Two-point calibration from measured pairs (December 2026)

Added in December 2026, after the research period, as a follow-up. Tool and simulation only, not tested on hardware: the measurement board was not built or measured, so no real calibration pairs exist yet, and every number in this section comes from synthetic data. [`analysis/calibration.py`](analysis/calibration.py) turns calibration pairs into the two constants the firmware needs for each channel, X = k · code + b, where code is the 12-bit ADC code and X is in V or A. A pair is a reference value read on a meter at the channel input and the mean ADC code read at the same time. For each board and channel the script draws the line through the lowest and the highest pair that are not clipped (code more than 2 steps away from 0 and from full scale) and uses the other pairs as a check of what is left after calibration.

[`hardware/measurement-board/calibration_template.csv`](hardware/measurement-board/calibration_template.csv) is the file to fill in on the bench: board name, channel, reference value, unit, mean ADC code, number of samples averaged and a note, with suggested points at 2, 10, 20, 30 and 38 V and A. With a filled file:

```
python analysis/calibration.py --pairs my_pairs.csv   # writes my_pairs_constants.csv next to it
```

Run without arguments, the script makes a synthetic example: four simulated boards of the Monte Carlo above, with the reference taken as exact and the code rounded to 12 bits without noise. The pairs are in [`analysis/results/calibration_synthetic_pairs.csv`](analysis/results/calibration_synthetic_pairs.csv), marked as synthetic in every row, and the constants in [`calibration_synthetic_constants.csv`](analysis/results/calibration_synthetic_constants.csv).

| Simulated board (synthetic) | Gain of the board | Offset of the board | k | b | Points used | Largest residual on the check pairs |
|---|---|---|---|---|---|---|
| sim-1 | 0.07158 V/V | -21.1 mV | 11.256 mV/code (+4.78%) | +289 mV | 2 and 40 V (0 V clipped) | 8.9 mV |
| sim-2 | 0.07216 V/V | -74.9 mV | 11.163 mV/code (+3.92%) | +1040 mV | 2 and 40 V (0 V clipped) | 4.7 mV |
| sim-3 | 0.07224 V/V | -3.8 mV | 11.154 mV/code (+3.83%) | +48 mV | 2 and 40 V (0 V clipped) | 4.7 mV |
| sim-4 | 0.07749 V/V | +20.0 mV | 10.398 mV/code (-3.21%) | -260 mV | 0 and 40 V | 5.2 mV |

The percentages are the difference of k from the nominal 10.742 mV/code of the firmware formula X = 40/3 · Vout. The script also repeats the calibration on 20,000 simulated boards for four choices of the two calibration voltages and gives the largest error of the calibrated reading over 0 to 40 V that comes from rounding the two calibration codes (the rounding of the reading itself, up to half a step, comes on top of it). Results in [`calibration_mc.csv`](analysis/results/calibration_mc.csv):

| Calibration voltages | Boards where the low point is clipped | Error of the constants, median | 99% of boards | Worst board |
|---|---|---|---|---|
| 0 and 40 V | 49% | 3.8 mV | 5.5 mV | 5.7 mV |
| 2 and 38 V | 0% | 4.0 mV | 5.9 mV | 6.2 mV |
| 5 and 35 V | 0% | 4.4 mV | 6.9 mV | 7.4 mV |
| 10 and 30 V | 0% | 5.4 mV | 10.0 mV | 11.5 mV |

![Synthetic calibration pairs, reading error before and after calibration and error of the constants for four choices of calibration voltages](images/calibration.png)

What the synthetic example shows:

- **The low point must stay above the dead zone.** About half of the simulated boards have a negative offset and read 0 near 0 V, so a calibration at 0 V would fail on them. The script detects the clipped pairs and moves to the next one; on the four example boards the error of the calibrated reading, rounding of the reading included, is at most 10.8 mV above the dead zone, about one ADC step (10.7 mV), against errors of up to 2.5 V with the nominal scale.
- **The two points should be far apart.** The rounding of each calibration code is at most half a step, and the error it gives to the line grows outside the two points. With 2 and 38 V the error of the constants stays below 6.2 mV on every simulated board; with 10 and 30 V it reaches 11.5 mV, more than one ADC step. Points at about 2 V and 38 V, the ones in the template, keep the low point above the dead zone of all simulated boards (largest 1.76 V in the Monte Carlo) and the error close to that of a calibration at 0 and 40 V.
- In this model the reference is exact and there is no noise. On a bench the meter accuracy, the noise and the drift would add to these numbers, and averaging several samples for each pair would reduce the noise; none of this is modelled here.

A test in [`tests/test_analysis.py`](tests/test_analysis.py) checks the two-point line, the handling of clipped pairs, the synthetic example and the Monte Carlo results, and runs the script on the template and on a small file of pairs.

### 240 W synchronous buck at 100 kHz with bus ripple (December 2026)

Added in December 2026, after the research period, as a follow-up. Simulation only, not tested on hardware: the 240 W bench prototype was sized but not built. [`analysis/buck_240w.py`](analysis/buck_240w.py) simulates the switched synchronous buck of the sizing in the section on the next stage: 1 Ω load at 15.5 V (240 W), L = 28.5 µH, C = 2 x 680 µF, 100 kHz, DC bus from 26 to 36 V with 32 V nominal. The switches, the inductor and the capacitors are ideal (no on resistance, dead time, winding resistance or ESR). In a synchronous buck the low side switch conducts whenever the high side is off, so the inductor current may reverse and the converter stays in continuous conduction at any load. The state is propagated exactly over each switch interval with matrix exponentials, so the duty cycle is not quantized by an integration step.

The DC bus is the rectified 60 Hz mains, so it carries a ripple at 120 Hz, modeled as a sine added to the DC voltage. The sizing gives 2.5 V peak to peak with 28 mF; the same bus current gives 2.5 V x 28 / 60 = 1.17 V with the 60 mF of the bill of materials. The simulation uses 1.17 V and, as harder cases, 2.5 V and 5 V. A sine has the fundamental of the real ripple of a capacitor input rectifier but not its harmonics.

The controller is the digital cascaded PI of the previous sections (Tustin, sampled once per period at the start of a center-aligned PWM period, duty cycle applied in the next period, limited to 0 to 0.95 with conditional integration), with the gains of the digital rule (fc_i = fsw / 20, PI zero at fc_i / 4, fc_v = fc_i / 5, zero on the RC pole) for the 32 V bus: Kp_i = 0.0280, Ki_i = 220, Kp_v = 8.55 and Ki_v = 6283. The README rule (fc_i = fsw / 10, zero at fc_i) gives -15.5° on the sampled current loop here as well, so it is not used. Test sequence: steady state with the bus ripple, load from 1 Ω to 0.8 Ω (25% more power) at 40 ms and back at 50 ms. The same steady state is also run with a fixed duty cycle of 15.5 V / Vbus (open loop) for comparison.

| Bus | Sampled phase margins, current and voltage loops | Inductor ripple (peak to peak) | 120 Hz output ripple, bus 1.17 V / 2.5 V / 5 V | Same with a fixed duty cycle | Duty cycle range, bus 5 V | Load step 1 to 0.8 Ω: dip, back within 1% |
|---|---|---|---|---|---|---|
| 26 V | 50.8° at 4.25 kHz, 87.1° | 2.27 A (14.6%) | 7.7 / 16.5 / 33.4 mV | 0.71 / 1.52 / 3.05 V | 0.54 to 0.66 | -0.31 V (-2.0%), 1.6 ms |
| 32 V | 48.6° at 5.16 kHz, 87.8° | 2.85 A (18.4%) | 5.1 / 10.9 / 21.9 mV | 0.58 / 1.24 / 2.48 V | 0.45 to 0.53 | -0.32 V (-2.1%), 1.6 ms |
| 36 V | 46.7° at 5.78 kHz, 88.1° | 3.13 A (20.2%) | 4.0 / 8.6 / 17.3 mV | 0.51 / 1.10 / 2.20 V | 0.40 to 0.46 | -0.32 V (-2.1%), 1.7 ms |

The inductor ripple is for the 1.17 V bus ripple; the 120 Hz output ripple is the peak to peak value of the output voltage averaged over each switching period, over two periods of the bus ripple.

What the simulation shows:

- **The current loop rejects the bus ripple.** With a fixed duty cycle the output follows the bus, 0.58 V peak to peak at 32 V for 1.17 V on the bus (a little more than D x 1.17 V because the 808 Hz LC resonance lifts the 120 Hz response). With the cascaded PI the output ripple at 120 Hz falls to 5.1 mV, 0.03% of 15.5 V, which is 47 dB below the bus ripple (44 dB at 26 V, 49 dB at 36 V). The ratio is the same for the three ripple amplitudes, so the loop stays linear, and it agrees within 0.1 dB with the averaged linear model of the same loops with a delay of 1.5 periods, which the script also computes.
- **Same margins as the three operating points.** The rule places the crossovers relative to L, C and fsw, so at the 32 V design point the sampled current loop has 48.6°, as at the 12, 60 and 120 W points. The current loop gain is proportional to the bus voltage, so at 36 V the margin falls to 46.7° and at 26 V it rises to 50.8°; the gains designed for 32 V can stay as they are over the whole bus range.
- **Ripple and duty cycle match the sizing.** The inductor ripple is 20.2% at 36 V, the 20% of the sizing at the highest bus voltage, and less at lower voltages. The duty cycle moves around 15.5 V / Vbus, 0.43 to 0.60 from 36 to 26 V, and the 120 Hz swing adds about ±0.06 with 5 V of bus ripple, far from the 0.95 limit. The switching ripple of the output is 2.6 mV peak to peak with these ideal capacitors.
- **Load step.** At 100 kHz the loops are five times faster than at 20 kHz, so a 25% load step moves the output by only about 2% and it is back within 1% in about 1.6 ms, at every bus voltage.
- The losses, the dead time, the capacitor ESR and the transformer and rectifier are not part of this model; the bus is an ideal source with a sine ripple. The currents and stresses of the parts are a later step (see the next section).

![120 Hz output ripple with and without the loop, switching waveforms, load step and rejection of the bus ripple of the 240 W buck](images/buck-240w.png)

The results of every case are written to [`analysis/results/buck_240w.csv`](analysis/results/buck_240w.csv), and a test in [`tests/test_analysis.py`](tests/test_analysis.py) checks the values of the table and the agreement with the averaged model.

```
python analysis/buck_240w.py   # nine bus cases with the closed loop and the fixed duty cycle, CSV and figure (about 6 s)
```

### Current stresses of the 240 W buck (December 2026)

Added in December 2026, after the research period, as a follow-up. Simulation only, not tested on hardware: the 240 W bench prototype was sized but not built, and nothing here was measured. [`analysis/buck_240w_stress.py`](analysis/buck_240w_stress.py) takes the converter of the previous section (1 Ω load at 15.5 V, L = 28.5 µH, 2 x 680 µF, 100 kHz, ideal switches, inductor and capacitors) and gives the currents that the parts of the sizing have to carry: RMS, average and peak currents of the high side and low side MOSFETs and of the inductor, the RMS current of the output capacitors, and the switching frequency part of the bus capacitor current (the pulsed input current of the buck minus its average, which the bus capacitors supply).

The currents are computed in two ways: with the closed form of the triangular inductor current (ripple ΔI = (Vbus - Vo) D / (L fsw), peak Io + ΔI/2, inductor RMS sqrt(Io² + ΔI²/12), high side RMS sqrt(D) times that, low side RMS sqrt(1 - D) times that, output capacitor RMS ΔI/sqrt(12), bus capacitor RMS sqrt(D (Io² + ΔI²/12) - (D Io)²)), and from the exact periodic steady state of the switched converter (matrix exponentials, sampled finely inside each switch interval). The two agree within 0.2% at the three bus voltages. The highest inductor current is also taken from the closed loop simulation of `buck_240w.py`, with the 120 Hz bus ripple and the load step from 1 Ω to 0.8 Ω, and the closed form is repeated at the ends of the 27 to 33 µH inductor range of the sizing.

| Bus (DC) | Duty cycle | Inductor ripple, peak, RMS | High side MOSFET RMS / average | Low side MOSFET RMS / average | Output capacitors RMS (total, each) | Bus capacitor RMS at the switching frequency | Bus average current |
|---|---|---|---|---|---|---|---|
| 26 V | 0.596 | 2.20 A, 16.60 A, 15.51 A | 11.98 / 9.24 A | 9.86 / 6.26 A | 0.63 A, 0.32 A | 7.62 A | 9.24 A |
| 32 V | 0.484 | 2.80 A, 16.90 A, 15.52 A | 10.80 / 7.51 A | 11.15 / 7.99 A | 0.81 A, 0.41 A | 7.77 A | 7.51 A |
| 36 V | 0.431 | 3.10 A, 17.05 A, 15.53 A | 10.19 / 6.67 A | 11.72 / 8.83 A | 0.89 A, 0.45 A | 7.70 A | 6.67 A |

Harder cases, highest inductor current:

| Case | Highest inductor current |
|---|---|
| 1 Ω, 27 µH (lowest inductance of the range), bus 36 V | 17.13 A (ripple 21.1%) |
| 0.8 Ω in steady state (25% more power), bus 26 / 36 V | 20.47 / 20.92 A |
| 0.8 Ω and 27 µH, bus 36 V | 21.01 A |
| Closed loop with 1.17 V of bus ripple, load step 1 to 0.8 Ω, bus 26 / 32 / 36 V | 20.49 / 20.79 / 20.93 A |
| Closed loop with 5 V of bus ripple, load step 1 to 0.8 Ω, bus 26 / 32 / 36 V | 20.58 / 20.85 / 20.98 A |

Comparison with the sizing in the section on the next stage:

- **Inductor.** The ripple is 3.10 A at 36 V, 20.0% of the 15.5 A load current, as in the sizing (14% at 26 V). The peak current is 17.1 A at 240 W and 21.0 A in the worst case simulated here (25% load step with 27 µH at 36 V). The loop has almost no overshoot on the inductor current after the step: the peak in the closed loop is within 0.1 A of the steady state peak at 0.8 Ω. The saturation current of 22 to 25 A of the sizing is above all these cases, with a margin of about 1 A (5%) to 22 A and 4 A to 25 A. The start up is not simulated here, so the soft start and current limit of the earlier section would have to keep the start up current under the same value. The inductor carries 15.5 A RMS, almost all of it DC.
- **MOSFETs.** In a synchronous buck the high side carries the current for D of the period and the low side for 1 - D, so the high side is the more stressed switch at low bus voltage (12.0 A RMS at 26 V) and the low side at high bus voltage (11.7 A RMS at 36 V), 15.0 A and 14.6 A with the 0.8 Ω load. The peak current of both is the inductor peak. With ideal switches the drain voltage is the bus voltage, 38.5 V at most with 5 V of ripple on a 36 V bus, about half of the 75 V rating of the IRFB3077 of the sizing; the ringing of the switch node and the dead time are not modeled.
- **Output capacitors.** The ripple current is small, 0.89 A RMS at 36 V for the two capacitors together (0.45 A each, 0.47 A each with 27 µH), because the inductor ripple is only 20%.
- **Bus capacitors.** The buck draws a pulsed current from the bus, so the bus capacitors carry 7.6 to 7.8 A RMS at 100 kHz and its harmonics at 240 W (9.5 to 9.7 A with the 0.8 Ω load). The sizing gives the bus capacitance from the 120 Hz voltage ripple; the ripple current rating of the bus capacitors also has to cover this switching current, on top of the 120 Hz current from the rectifier, which is not modeled here.
- **Average bus current.** Po / Vbus, 6.7 A at 36 V to 9.2 A at 26 V (11.5 A with the 0.8 Ω load at 26 V). The peak and RMS currents of the bridge rectifier and of the transformer depend on the charging pulses of the 60 mF bus and are not part of this model.

Limits: ideal switches, inductor and capacitors, so there is no conduction or switching loss, no dead time, no winding resistance and no ESR, and the bus is an ideal source with a sine ripple. The values are the currents the parts have to carry; the losses and temperatures that follow from them depend on the parts chosen and are not computed here.

![Waveforms of one period, RMS currents at the three bus voltages, inductor current during the load step and peak inductor current against bus voltage and inductance](images/buck-240w-stress.png)

The currents of every case are written to [`analysis/results/buck_240w_stress.csv`](analysis/results/buck_240w_stress.csv), and a test in [`tests/test_analysis.py`](tests/test_analysis.py) checks the agreement of the closed form with the exact steady state, the values of the tables and the peak against the 22 A of the sizing.

```
python analysis/buck_240w_stress.py   # closed form, exact steady state and six closed loop runs, CSV and figure (about 5 s)
```

## Timeline

- 2025 to July 2026: research period: load model, converter design for the three operating points, cascaded PI design and measurement board design.
- May 2026: sizing and preliminary bill of materials of the 240 W bench prototype (not built).
- December 2026, after the research period: follow-up study in simulation and software only (automated tests, capacitor ESR, digital PI, C implementation, soft start and current limit, gains per operating point, battery sag, loss estimate, voltage channel simulation, tolerances and calibration, 240 W buck and its current stresses).

## Repository structure

```
analysis/buck_cascade_design.m   cascaded PI design and simulation (MATLAB)
analysis/buck_plants.m           duty-to-current and duty-to-voltage plants (MATLAB, with L = 330 µH)
analysis/verify_cascade.py       check of the analytic gains (Python)
analysis/switching_simulation.py PWM simulation: ripple and closed loop (Python)
analysis/measurement_board.py    transfer functions and resolution of the board (Python)
analysis/esr_ripple.py           output ripple against capacitor ESR, exact steady state (Python)
analysis/digital_pi.py           Tustin PI sampled at the switching frequency with one period of delay (Python)
analysis/soft_start.py           reference ramp and current limit with the digital PI (Python)
analysis/gains_per_point.py      PI gains of both rules at the three operating points (Python)
analysis/battery_sag.py          battery 24 to 21 V and load steps at the three operating points (Python)
analysis/losses.py               loss and efficiency estimate with example device parameters (Python)
analysis/tolerance_mc.py         Monte Carlo of the voltage channel tolerances (Python)
analysis/calibration.py          two-point calibration constants from measured pairs, synthetic example (Python)
analysis/buck_240w.py            switched 240 W synchronous buck at 100 kHz with 120 Hz bus ripple (Python)
analysis/buck_240w_stress.py     RMS and peak currents of the parts of the 240 W buck (Python)
analysis/results/                CSV output of the analysis scripts
firmware/pi_cascade.c, .h        cascaded PI in C with anti-windup (PC tests only, not run on a microcontroller)
tests/test_analysis.py           tests of the Python scripts (run in GitHub Actions)
tests/test_pi_cascade.c          unit checks of the C controller and replay of a Python trace
tests/test_firmware.py           builds the C controller with gcc and compares it with the Python simulation
hardware/measurement-board/      schematic, PCB layout, Gerber files, BOM and calibration template
hardware/measurement-board/sim/  ngspice netlist of the voltage channel output stage and its run script
images/                          plots and board images
```

Comments in the MATLAB scripts are in Portuguese.

## How to reproduce

- **MATLAB:** run `analysis/buck_cascade_design.m` (Control System Toolbox). Parameters are at the top of the script.
- **Python:** `pip install control numpy matplotlib`, then `python analysis/verify_cascade.py`, `python analysis/switching_simulation.py`, `python analysis/measurement_board.py`, `python analysis/esr_ripple.py`, `python analysis/digital_pi.py`, `python analysis/soft_start.py`, `python analysis/gains_per_point.py`, `python analysis/battery_sag.py`, `python analysis/losses.py`, `python analysis/tolerance_mc.py`, `python analysis/calibration.py`, `python analysis/buck_240w.py` and `python analysis/buck_240w_stress.py` (also need scipy, which comes with `control`). To run the tests: `pip install pytest`, then `pytest tests` (the C tests also need gcc, and the voltage channel test needs ngspice).
- **Board:** `hardware/measurement-board/gerber.zip` can be sent directly to a PCB manufacturer. `bom.csv` lists every component with its designator.

## Credits

Research supervised by Prof. Renata Oliveira de Sousa (UTFPR).

## Attribution and usage

This repository is shared for portfolio and educational purposes. It comes from undergraduate research supervised by Prof. Renata Oliveira de Sousa. No license is granted for reuse or redistribution of the scripts, board files, images or text. If you want to use any of it, please contact me on [LinkedIn](https://www.linkedin.com/in/felipe-m-k-m-martins).

## Author

Felipe Martins, Mechatronics Engineering student at UTFPR, double degree at ENSTA.
[LinkedIn](https://www.linkedin.com/in/felipe-m-k-m-martins)
