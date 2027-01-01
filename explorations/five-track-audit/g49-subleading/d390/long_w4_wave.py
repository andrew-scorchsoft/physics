"""Longer W4 runs behind the numbers in W4-WAVE.md.  One case per process, 1 to 2 minutes each:
  python3 long_w4_wave.py tangent 3 0.0125     python3 long_w4_wave.py normal 7 0.00625
Uses the functions of check_w4_wave.py. Singlet tends to -1 and triplet to 0 as a=q_par^2 -> 0."""
import sys
from pathlib import Path
src = Path(__file__).with_name('check_w4_wave.py').read_text().split('# ---- 1. integrand')[0]
exec(compile(src, 'check_w4_wave.py', 'exec'))
ref, seed, a = sys.argv[1], int(sys.argv[2]), float(sys.argv[3])
KNOWN = {.1: -.716017, .05: -.8360207, .025: -.9105566, .0125: -.9528653, .00625: -.9756718}
q, l, pol = kin(a, seed, ref); nv = 10; v0 = .006
A, B = contact(v0**2, q, pol, a, n=9, nr=9); S, T = v0**2*A, v0**2*B
for lo, hi in ((v0, min(.3, 3*a)), (min(.3, 3*a), 1)):
    for x, y in zip(*gl(nv, lo, hi)):
        A, B = contact(x*x, q, pol, a, n=9, nr=9); S += 2*x*y*A; T = T + 2*x*y*B
S = S.real; say(ref, seed, a, 'singlet %.7f' % S, 'triplet max %.6f' % abs(T).max())
if a in KNOWN: assert abs(S-KNOWN[a]) < 2e-5
if a == .0125:   # Richardson in a, using the values above
    F = [KNOWN[.1], KNOWN[.05], KNOWN[.025], S]; k = 1
    while len(F) > 1: F = [(2**k*F[i+1]-F[i])/(2**k-1) for i in range(len(F)-1)]; k += 1
    say('extrapolated singlet %.5f' % F[0]); assert abs(F[0]+1) < 5e-3
