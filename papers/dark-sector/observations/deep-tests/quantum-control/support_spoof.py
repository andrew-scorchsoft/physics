"""An equal-time position twin with zero population on the original momentum shell."""
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import j0

HERE = Path(__file__).resolve().parent


def check(size):
    # Total momentum is zero. Array axes are components of relative position.
    axis = 2 * np.pi * np.arange(size) / size
    rx, ry = np.meshgrid(axis, axis, indexing="ij")
    before = np.cos(rx) - np.cos(ry)
    before /= np.linalg.norm(before)
    root = brentq(j0, 2, 3, xtol=1e-15)
    after = before * np.exp(1j * root * np.cos(5 * rx))
    def momentum(psi):
        return abs(np.fft.fft2(psi, norm="ortho"))**2
    original, twin = momentum(before), momentum(after)
    modes = np.fft.fftfreq(size, 1 / size)
    px, py = np.meshgrid(modes, modes, indexing="ij")
    square_k = px**2 + py**2
    shell = square_k == 1
    same = float(np.abs(abs(before)**2 - abs(after)**2).sum() / 2)
    assert same < 1e-14 and twin[shell].sum() < 1e-25
    delay = 0.05  # E_R times elapsed physical time / hbar; two free particles
    evolved = np.fft.ifft2(np.fft.fft2(after) * np.exp(-2j * square_k * delay))
    delayed_S = float(2 + 2 * np.sum(abs(evolved)**2 * np.cos(rx + ry)))
    exact_S = float(2 - j0(2 * root * np.sin(10*delay)))
    assert abs(delayed_S - exact_S) < 1e-12
    return {"delayed_u": delay, "original_S_diagonal_at_delay": 1,
            "twin_S_diagonal_at_delay_fft": delayed_S, "twin_S_diagonal_at_delay_analytic": exact_S,
            "grid": size, "J0_zero": root, "position_total_variation": same,
            "original_four_mode_support_weight": float(original[shell].sum()),
            "twin_four_mode_support_weight": float(twin[shell].sum()),
            "twin_mean_kinetic_energy_over_original": float(np.sum(twin * square_k))}


def main():
    rows = [check(size) for size in (128, 256)]
    trials, efficiency = 1000, .9
    leak = -math.expm1(math.log(.05) / trials) / efficiency
    result = {"fourier_grid_checks": rows,
              "illustrative_independent_calibration_trials": trials, "outside_detection_lower_efficiency": efficiency,
              "zero_flags_95pct_upper_weight_outside": leak, "max_S_change_fixed_N2": 4 * math.sqrt(leak)}
    print(json.dumps(result,indent=2))
    (HERE / "support-results.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__ == '__main__':
    main()
