"""Test a necessary thermodynamic condition for the neutral Einstein class.

Run python slab.py (standard library only) to regenerate slab.csv.
These are published numerical estimates of CFT observables. No measured
real-time spectrum or raw Monte Carlo trajectories enter this calculation.

Amplitude source
  A. Bulgarelli, M. Caselle, A. Nada and M. Panero, Phys. Rev. E 112,
  064126 (2025), Table II, https://arxiv.org/html/2505.20403v2 .
  Use the 'This work' (nonequilibrium MC) and 'Bootstrap [47]' columns
  of Delta/N, in each case retaining the reported last-digit uncertainties.
  The authors describe finite-size fit dependence after their Eq. (12).
  They report the thermal bootstrap conversion in Table II via a private
  communication, based on J. Barrat et al., https://arxiv.org/abs/2411.00978 .
  We use the published table directly for both columns.

Independent source of normalisation
  rho = C_T/(N C_B), with C_B=3/(32 pi^2) for one real free scalar.
  N=1, C.-H. Chang et al., https://arxiv.org/pdf/2411.15300 , Table 1.
  N=2, M. Reehorst et al., https://arxiv.org/pdf/1911.05747 , Eq. (4)
  with the bootstrap assumptions of Table 1 and Fig. 3. Their free
  reference is one complex field, equivalent to two real scalars.
  N=3, S. M. Chester et al., https://arxiv.org/pdf/2011.14647 , Eq. (25).
  Their starred error is explicitly an estimate on a sample of points.

Conversion and cross-check
  On the periodic slab, the excess dimensionless free energy per area is
  Delta/L^2. Taking L=1/T as Euclidean time gives F/area=Delta T^3 and
  s=c_S T^2 with c_S=-3 Delta. See C. P. Herzog and A. Stergiou,
  https://arxiv.org/abs/2610.33179 , Eqs. (2)-(5), (37) and Table 1.
  They already combine the MC amplitudes with the bootstrap C_T values.
  We check their rounded ratios, then change the amplitude input while
  keeping C_T fixed. Only N=1,2,3 have both estimates in Table II.

The ratio xi=(c_S/C_T)/(4 pi^5/27) must be <=1 within the stated neutral
Einstein model. This is a conditional test on thermodynamic data alone.
Inputs in each pair of rows share rho. The quadrature errors are formal
first-order propagation assuming uncorrelated inputs. The lo,hi columns
vary each input over its quoted range and include opposite endpoints.
Neither procedure provides confidence levels or controls model systematics.
"""
import csv
from math import hypot, isclose, pi
from pathlib import Path


FREE_SCALAR_CT = 3/(32*pi**2)
EINSTEIN = 4*pi**5/27
# N, (rho, width), (Delta/N, width) MC, (Delta/N, width) thermal
# bootstrap, (c_S/C_T, width) MC as printed by Herzog and Stergiou.
DATA = (
    (1, (.946538675, .000000042), (-.1531, .0004), (-.1425, .0015), (51.08, .13)),
    (2, (.9442, .0006),           (-.1520, .0008), (-.137, .006),   (50.84, .27)),
    (3, (.944524, .000028),       (-.1505, .0007), (-.131, .006),   (50.32, .23)),
)


def main():
    rows = []
    for n, (rho, drho), mc, thermal, hs in DATA:
        ct = n*FREE_SCALAR_CT*rho
        for source, (amp, damp) in [('slab_MC', mc), ('thermal_bootstrap', thermal)]:
            assert -amp > damp > 0 and rho > drho > 0
            cs = -3*n*amp
            ratio = cs/ct
            dratio = ratio*hypot(damp/amp, drho/rho)
            xi = ratio/EINSTEIN
            dxi = dratio/EINSTEIN
            lo = 216*(-amp-damp)/(pi**3*(rho+drho))
            hi = 216*(-amp+damp)/(pi**3*(rho-drho))
            assert isclose(xi, -216*amp/(pi**3*rho), rel_tol=2e-15)
            assert lo < xi < hi
            if source == 'slab_MC':
                assert (round(ratio, 2), round(dratio, 2)) == hs
            label = 'above' if lo > 1 else ('below' if hi < 1 else 'straddles')
            print(f'O({n}) {source} xi={xi:.6f}  [{lo:.6f}, {hi:.6f}]  {label}')
            rows.append([n, source, amp, damp, rho, drho, cs, ct, ratio, dratio,
                         xi, dxi, lo, hi, label, *hs])
    with Path(__file__).with_suffix('.csv').open('w', newline='') as f:
        out = csv.writer(f, lineterminator='\n')
        out.writerow('N amplitude_source Delta_per_N dDelta_per_N rho drho cS CT '
                     'cS_over_CT dRatio_quad xi dxi_quad xi_lo xi_hi range_vs_one '
                     'HS_MC_ratio HS_MC_width'.split())
        out.writerows([[v if isinstance(v, str) else f'{v:.14g}' for v in row]
                       for row in rows])


if __name__ == '__main__':
    main()
