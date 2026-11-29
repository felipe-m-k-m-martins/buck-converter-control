"""Transfer functions, resolution and bandwidth of the measurement board.

Component values from the revision 3.0 schematic and bom.csv.
Usage: python measurement_board.py
"""
import math

# Voltage channel: divider, HCPL-7520 isolation amplifier, offset and gain stage
R1, R2, R3 = 1.3e6, 1.3e6, 13e3
R4, R5, R6, R7 = 10e3, 66.5e3, 49.9e3, 38.3e3
VREF = 5.0

k_div = R3 / (R1 + R2 + R3)
k_iso = VREF / 0.512            # HCPL-7520 gain with a 5 V reference
k_plus = R5 / (R4 + R5)
gain_v = (1 + R7 / R6) * k_plus * k_iso * k_div
offset_v = (1 + R7 / R6) * k_plus * VREF / 2 - R7 / R6 * VREF

# Current channel: LA55-P (1:1000) with a 75 ohm burden resistor, unity buffer
R_BURDEN = 75.0
gain_i = R_BURDEN / 1000

# Output RC filter, same on both channels
R_OUT, C_OUT = 100.0, 39e-9
fc = 1 / (2 * math.pi * R_OUT * C_OUT)

# 12-bit ADC with 3.3 V full scale
lsb = 3.3 / 4096


def main():
    print("Voltage channel")
    print(f"  divider ratio {k_div:.6f}, 40 V gives {40 * k_div * 1e3:.1f} mV at the isolator input")
    print(f"  vout = {gain_v:.6f} * Vmeas + {offset_v * 1e3:.2f} mV"
          f" (target 0.075 V/V, gain error {(gain_v / 0.075 - 1) * 100:+.2f}%)")
    print(f"  40 V gives {gain_v * 40 + offset_v:.3f} V; input resistance {(R1 + R2 + R3) / 1e6:.3f} Mohm,"
          f" {40 ** 2 / (R1 + R2 + R3) * 1e3:.2f} mW at 40 V")
    print("Current channel")
    print(f"  vout = {gain_i:.3f} * Imeas, 40 A gives {gain_i * 40:.2f} V;"
          f" burden dissipation {0.04 ** 2 * R_BURDEN:.2f} W at 40 A")
    print(f"Output filter cutoff: {fc / 1e3:.1f} kHz")
    print(f"12-bit ADC at 3.3 V: {lsb * 1e3:.3f} mV per step, that is"
          f" {lsb / 0.075 * 1e3:.1f} mV or {lsb / 0.075 * 1e3:.1f} mA at the input")
    print(f"1 mV of output offset is {1e-3 / 0.075 * 1e3:.1f} mV or mA at the input")


if __name__ == "__main__":
    main()
