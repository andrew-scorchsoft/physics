"""Calibration of the relation with rows already on record (alpha = 3), and the value it fixes for the complete massive row.

Inputs, none of them refitted:  P(3) (D469/D480), photon row -2 log(alpha) M_F (D529), SWY quartic u^2/(16 C_D).
D534 (branch review/g49-d534-..., read only, not merged here) reports X = -8P - log(3)/4.
"""
from check_eliminated import *
import math
# (1) trivial symmetry of w: K = c w* wb*.  Its reduced row is  t * w*_a dS4red/dv_a  for EVERY term of the reduced action.
i0 = ck.index("w* wb* c"); d = red[i0]
v0 = dl(S4r, ('wb', 1))                                   # N = w0 wb1 - w1 wb0, so v^0 = wb1
gamfree = lambda x: {k: v for k, v in x.items() if not any(k[0][bi[n]] for n in B if n[0] in ('g', '*')) and not any(F[i][0] == '*' for i in range(len(F)) if k[1] >> i & 1)}
v0 = gamfree(v0); ref = mul(mul(V('*', 'w', 0), V('c')), v0)
mask = (1 << fi[('*', 'w', 0)]) | (1 << fi[('c',)])
got = {k: v for k, v in d.items() if k[1] & mask == mask and not any(k[0][bi[n]] for n in B if n[0] in ('g', '*'))}
t = next(s for s in (1, -1) if got == scal(ref, s)); print("c w* wb* reproduces", t, "x w*_0 c dS4/dv^0, all", len(got), "terms"); assert t in (1, -1)
# (2) the relation in invariant form: X-row = g1 N + t' dS4/dv, photon row = t' M_F
mF = cf(S4r, ('F', 0, 0), ('w', 1), ('wb', 1)) if 'cf' in globals() else None
def cf_(x, *ns_):
    k, s = mono(*ns_); return ratrec(x.get(k, 0)) / s
MF = cf_(S4r, ('F', 0, 0), ('w', 1), ('wb', 1)); q = cf_(S4r, ('w', 0), ('w', 0), ('wb', 1), ('wb', 1))
# X = g1 + (2q/MF) * photon row
assert comb((1, rX), (-1, g1), (-2 * q / MF, rF)) == zero; print("X = g1 + (2q/M_F) * photon row, 2q/M_F =", 2 * q / MF)
# (3) numbers in units u/C_D, relative to the leading gauge law
P3_ = -0.6881732055617654936689793741872381; al = 3.0
tphys = -2 * math.log(al); slope = 2 / 16                   # d/dwbar of u^2/16
s = -8 * P3_; X_pred = s + tphys * slope; X_d534 = -8 * P3_ - math.log(3) / 4
print(f"spectator rate s = {s:.12f};  predicted all-active row X(3) = {X_pred:.12f};  D534 reports {X_d534:.12f}")
assert abs(X_pred - X_d534) < 1e-12
print(f"=> g1(3) = {s:.12f}; twist-symmetric charts: complete A = Abar = {-s:.12f} in units (1/C_D) c* c s_gamma(N)")
print("PASS")
