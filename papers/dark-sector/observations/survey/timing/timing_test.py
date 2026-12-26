#!/usr/bin/env python3
"""Map a harmonic halo scalar to published PTA limits and a white-noise sensitivity check.

Run: python timing_test.py > timing_results.csv
The bundled three-column input is a lossless selection of J1909-3744 columns
from seven Indian Pulsar Timing Array, Data Release 2, FORMAT 1 files.
Pass --verify-upstream to compare it to the pinned release over the network.
No timing residual likelihood or posterior is inferred by this calculation.
"""
import argparse
import csv
import hashlib
import io
import math
from pathlib import Path
import statistics
import sys
from urllib.request import urlopen


HERE = Path(__file__).resolve().parent
VERSION = 'e2806fcb2c238ec38dd80784dfcb1e6c82f54728'
SAMPLE = HERE / "j1909_timing.csv"
HBAR_EV_S = 6.582119569e-16
NEWTON_G = 6.67430e-11
EV_TO_KG = 1.602176634e-19 / 299792458**2
DAY = 86400.0
DENSITY = 0.4  # local energy density in GeV/cm^3


def verify_upstream():
    output = io.StringIO()
    writer = csv.writer(output, lineterminator="\n")
    writer.writerow(("topocentric_mjd", "toa_error_us", "integration_s"))
    for line in (HERE/"j1909_manifest.txt").read_text().splitlines():
        source, blob = line.split()
        url = f"https://raw.githubusercontent.com/inpta/InPTA.DR2/{VERSION}/{source}"
        with urlopen(url, timeout=30) as response:
            payload = response.read()
        digest = hashlib.sha1(f"blob {len(payload)}\0".encode() + payload).hexdigest()
        if digest != blob:
            raise RuntimeError(f"upstream blob differs for {source}")
        for record in payload.decode().splitlines():
            cols = record.split()
            if cols and cols[0].startswith("J1909-3744_"):
                writer.writerow((cols[2], cols[3], cols[cols.index("-tobs")+1]))
    if output.getvalue() != SAMPLE.read_text():
        raise RuntimeError("timing columns differ from the pinned source")


def phase_signal(mass_ev):
    # omega is angular frequency of the local scalar. Pressure oscillates at 2 omega.
    omega = mass_ev/HBAR_EV_S
    rho_mass = DENSITY * 1e9 * EV_TO_KG * 1e6  # kg/m^3
    potential = math.pi*NEWTON_G*rho_mass/omega**2
    return omega/math.pi, potential, potential/(2*omega)


def quoted_fraction(mass):
    """Rounded bands described in Smarra et al. 2023's Results; conditional on that analysis."""
    if 1e-24 <= mass < 10**-23.7:
        return 0.15/DENSITY
    if 10**-23.7 <= mass <= 10**-23.4:
        return 0.30/DENSITY
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-upstream", action="store_true")
    args = parser.parse_args()
    if args.verify_upstream:
        verify_upstream()

    with SAMPLE.open(newline="") as source:
        data = [(float(r["topocentric_mjd"]), float(r["toa_error_us"])*1e-6,
                 float(r["integration_s"])) for r in csv.DictReader(source)]
    if len(data) != 4160 or min(d[1] for d in data) <= 0:
        raise ValueError("unexpected data count or uncertainty")
    days = sorted(set(int(d[0]) for d in data))
    gaps = [b-a for a,b in zip(days, days[1:])]
    precision = math.sqrt(sum(1/d[1]**2 for d in data))
    summary = (f"TOAs={len(data)}, distinct MJD days={len(days)}, "
               f"span={max(d[0] for d in data)-min(d[0] for d in data):.4f} d, "
               f"median distinct-day gap={statistics.median(gaps)} d, "
               f"unaveraged envelope effective uncertainty={1e9/precision:.4f} ns")
    print(summary,file=sys.stderr)
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("mass_eV","pressure_frequency_Hz","period_days","dimensionless_potential",
                     "single_endpoint_amplitude_s","two_endpoint_white_snr_upper",
                     "EPTA_2023_published_fraction_bound_approx","EPTA_2023_searched"))
    for mass in (1e-24,1.5e-24,3e-24,1e-23,1e-22,1e-20,3e-20,1e-19):
        f, psi, amp = phase_signal(mass)
        # For fixed endpoint densities 0.4 each, any two endpoint phases satisfy
        # |s_i|<=2 amp, independently of aliasing and observation times.
        # The norm below is deliberately optimistic: independent formal errors,
        # known timing/noise model, no fitting penalty, no integration attenuation.
        snr = 2*amp*precision
        bound = quoted_fraction(mass)
        writer.writerow((f"{mass:.8g}",f"{f:.9g}",f"{1/(f*DAY):.9g}",f"{psi:.9g}",
                         f"{amp:.9g}",f"{snr:.9g}","" if bound is None else f"{bound:.4g}",
                         1e-24 <= mass <= 1e-22))
    numerical = phase_signal(1e-22)[1]
    if abs(numerical/6.52e-18-1) > 0.01:
        raise RuntimeError("independent SI normalization differs from EPTA eq. 4")


if __name__ == "__main__":
    main()
