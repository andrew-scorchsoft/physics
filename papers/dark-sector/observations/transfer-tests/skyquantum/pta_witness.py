"""Recompute the tensor occupation and separable-bound comparison from NANOGrav v2."""

import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile

import numpy as np


URL = "https://zenodo.org/records/21844115/files/ceffyl_data.zip?download=1"
SHA256 = "9784c9d047f437a138bb8ede41b6a93aa87d530e9557f7225617df4cb82068a5"
# The space before the final slash is part of the original member name.
MEMBER = "ceffyl_data/30f_fs{hd}_ceffyl /"
NUISANCE_MEMBER = "ceffyl_data/30f_fs{hd+mp+dp+cp}_ceffyl_hd-only/"
YEAR = 365.25 * 24 * 3600  # Julian year in seconds
PLANCK_TIME = 5.391247e-44  # seconds, CODATA 2022
BIN_PROBABILITIES = [0.05, 0.50, 0.95]


def load_data(archive):
    if archive is None:
        with urlopen(URL, timeout=60) as reply:
            payload = reply.read()
    else:
        payload = archive.read_bytes()
    if hashlib.sha256(payload).hexdigest() != SHA256:
        raise ValueError("The SHA-256 does not match the pinned v2.0.0 release.")
    return payload


def read_spectrum(payload, member):
    with ZipFile(io.BytesIO(payload)) as files:
        def read(name):
            return np.load(io.BytesIO(files.read(member + name + ".npy")), allow_pickle=False)

        return read("freqs"), read("log10rhogrid"), read("density")[0]


def quantiles(grid, log_density):
    # The release stores the natural logarithm of a density with respect to log10(rho/s).
    pdf = np.exp(log_density)
    cumulative = np.r_[0.0, np.cumsum(np.diff(grid) * (pdf[:-1] + pdf[1:]) / 2)]
    integral = cumulative[-1]
    return np.interp(BIN_PROBABILITIES, cumulative / integral, grid), integral


def witness(n):
    """Fractional pure-state excess above the separable |M| bound, and phase spread."""
    # Rationalisation and log1p avoid loss of the quantum correction at huge n.
    relative_excess = (1 / n) / (math.sqrt(1 + 1 / n) + 1)
    phase_sigma = math.sqrt(math.log1p(1 / n))
    return relative_excess, phase_sigma


def spectrum_rows(payload, member):
    frequencies, grid, densities = read_spectrum(payload, member)
    assert densities.shape == (len(frequencies), len(grid)) and np.all(np.diff(grid) > 0)
    duration = 1 / frequencies[0]
    np.testing.assert_allclose(frequencies * duration, np.arange(1, 31), atol=1e-10)
    # A low-occupation unit check against a direct subtraction.
    np.testing.assert_allclose(witness(1)[0], math.sqrt(2) - 1, rtol=1e-14)
    rows, integrals = [], []
    for i, (f, density) in enumerate(zip(frequencies, densities, strict=True), 1):
        q, integral = quantiles(grid, density)
        integrals.append(float(integral))
        h = math.sqrt(12 * math.pi**2 * f**3 * duration) * 10**q
        n = h**2 / (64 * math.pi * (PLANCK_TIME * f)**2)
        # Direct residual-domain result checks the strain conversion algebra.
        np.testing.assert_allclose(n, (3 * math.pi / 16) * duration * f * (10**q / PLANCK_TIME)**2)
        row = {"bin": i, "frequency_nHz": f * 1e9}
        for name, values in [("log10rho_s", q), ("hc", h), ("n", n)]:
            for suffix, value in zip(("q05", "q50", "q95"), values, strict=True):
                row[f"{name}_{suffix}"] = float(value)
        row["relative_excess_at_median"], row["phase_sigma_rad_at_median"] = witness(n[1])
        rows.append(row)
    assert max(abs(value - 1) for value in integrals) < 0.01
    return rows, duration, (min(integrals), max(integrals))


def run(archive, output):
    payload = load_data(archive)
    rows, duration, integrals = spectrum_rows(payload, MEMBER)
    control, control_duration, _ = spectrum_rows(payload, NUISANCE_MEMBER)
    output.mkdir(parents=True, exist_ok=True)
    for name, values in [("quantiles.csv", rows), ("nuisance-control.csv", control)]:
        with (output / name).open("w", newline="") as target:
            writer = csv.DictWriter(target, fieldnames=values[0].keys(), lineterminator="\n")
            writer.writeheader()
            writer.writerows(values)
    tau_years = 1e10
    summary = {
        "data_doi": "10.5281/zenodo.21844115",
        "data_sha256": SHA256,
        "input_product": MEMBER.strip("/"),
        "spectrum": "Hellings-Downs correlated free spectrum, 30 one-dimensional marginals",
        "time_span_julian_years": float(duration / YEAR),
        "min_max_integral_of_exp_logkde": [min(integrals), max(integrals)],
        "illustrative_phase_delay_julian_years": tau_years,
        "top_hat_response_amplitude_upper_bound": float(duration / (2 * math.pi * YEAR * tau_years)),
        "selected_bins": [rows[0], rows[4]],
        "nuisance_control_time_span_julian_years": float(control_duration / YEAR),
        "hd_with_monopole_dipole_uncorrelated_control_n_q50_bins_1_5": [control[0]["n_q50"], control[4]["n_q50"]],
    }
    (output / "results.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="Use a locally downloaded ceffyl_data.zip.")
    parser.add_argument("--output", type=Path, default=Path("."))
    args = parser.parse_args()
    run(args.archive, args.output)
