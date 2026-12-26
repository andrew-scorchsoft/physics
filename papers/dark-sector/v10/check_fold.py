"""Reproduce the fold and its benchmark in the v10 manuscript (Python 3)."""

from math import exp, expm1


def fold(b):
    """One positive root of the strictly decreasing logarithmic derivative."""
    if b <= 0:
        raise ValueError("The benchmark assumes b > 0.")

    def log_slope(s):
        return 2 / (b + s) - 1 + 1 / expm1(s)

    low, high = 0.0, 4.0
    # At s=4 and all positive b, the slope is strictly negative.
    for _ in range(64):
        mid = (low + high) / 2
        if log_slope(mid) > 0:
            low = mid
        else:
            high = mid

    s = (low + high) / 2
    h_max = (b + s) ** 2 * exp(-s) * (-expm1(-s))
    return s, h_max


if __name__ == "__main__":
    b = 1.0
    omega_phase = 0.265
    amplitude_over_critical_density = 0.685
    # Today's actual radius equals the bare potential centre in this example.
    eta_today = b * omega_phase / (2 * amplitude_over_critical_density)
    s_crit, h_max = fold(b)
    scale_factor = (eta_today / h_max) ** (1 / 3)
    print(f"s_crit={s_crit:.9f}  h_max={h_max:.9f}")
    print(f"eta_today={eta_today:.9f}  a_fold={scale_factor:.9f}"
          f"  z_fold={1 / scale_factor - 1:.9f}")
