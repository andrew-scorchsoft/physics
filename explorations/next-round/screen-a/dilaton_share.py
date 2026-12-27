"""T02-17, a quick look (not a kill). The heterotic amplitude for four gravitons with 4D
polarisations is s^4 * VS * (1 - lam*t*u/(1+s)) with lam = 1; lam = 0 is type II.
The lam term carries the massless scalar pole at s = 0. In D dimensions part of that pole is
the graviton itself (trace over the other D-4 directions) and the rest is the dilaton.
Removing the dilaton means lowering lam, and any lam between 0 and 1 is an average of two
positive amplitudes. So this slice of the problem cannot force a dilaton."""
from fractions import Fraction as F
import sys; sys.argv = [sys.argv[0], "2"]
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()): from satellites import residue, gegen, project, mul
# strength of exchange between two Gauss-Bonnet sources, units of (coupling)^2/M^2
for D in (5, 6, 10, 26):
    d = D - 4; grav = F(d * d) / F(d * (d + 2), 2); tot = F(2)
    print(f"D={D}: graviton trace {grav}, dilaton {tot-grav} (= 4/(D-2)); dilaton share of the pole {(tot-grav)/tot}")
C = gegen(4, 60)
for lam in (F(1), F(3, 4), F(-1)):
    neg = []
    for n in range(1, 26):
        tu = [F(n * n, 4), F(0), F(-n * n, 4)]                     # t*u at s=n
        fac = [F(1) - lam * tu[0] / (1 + n), F(0), -lam * tu[2] / (1 + n)]
        c = project(mul(residue(n, 0), fac), C)
        neg += [(n, J) for J, v in enumerate(c) if v < 0]
    print(f"lam={lam}: negative partial waves up to level 25: {len(neg)}", neg[:3])
