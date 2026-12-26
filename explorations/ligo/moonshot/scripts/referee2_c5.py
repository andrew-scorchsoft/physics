"""Referee 2: recompute the C5 distances. Kerr, G=c=1, M=1, then SI."""
import numpy as np
from mpmath import mp, mpf, log, sqrt, findroot, quad, pi, acos, cos
mp.dps = 40
G, c, Ms = mpf('6.67430e-11'), mpf(299792458), mpf('1.98847e30')
def run(Mdet=67.9, a=0.6725, alpha=4*log(2), verbose=True):
    a = mpf(a); L = G*mpf(Mdet)*Ms/c**2
    rp, rm = 1+sqrt(1-a*a), 1-sqrt(1-a*a)
    kap = (rp-rm)/(4*rp); T = 16*pi**2/(kap*alpha)          # hbar D = kappa alpha/(8 pi)
    lr = 2*(1+cos(mpf(2)/3*acos(-a)))                       # prograde light ring
    lrr = 2*(1+cos(mpf(2)/3*acos(a)))
    rs = lambda d: (rp+d) + (2*rp*log(d/2) - 2*rm*log((rp-rm+d)/2))/(rp-rm)
    out = {}
    for name, ref in (("prograde ring", lr), ("retrograde ring", lrr), ("r=3M", mpf(3))):
        for w, frac in (("T", 1), ("T/2", mpf(1)/2)):
            target = rs(ref-rp) - T*frac/2
            ld = findroot(lambda u: rs(mp.e**u)-target, (target-rp)*(rp-rm)/(2*rp)); d = mp.e**ld
            for th, x2 in (("equator", 0), ("pole", 1)):
                # proper radial distance: int sqrt((r^2+a^2 cos^2)/((r-rp)(r-rm))) dr, r=rp+s^2
                ell = quad(lambda s: 2*sqrt(((rp+s*s)**2+a*a*x2)/(rp-rm+s*s)), [0, sqrt(d)])*L
                out[name, w, th] = float(ell)
    if verbose:
        ts = L/c
        print("kappa M=%.5f  T=%.2f M = %.2f ms  1/T=%.2f Hz  kappa T=%.2f  mOmega_H/2pi=%.1f Hz" % (kap, T, T*ts*1e3, 1/(T*ts), kap*T, a/rp/2/pi/ts))
        for k, v in out.items(): print("  %-16s %-4s %-8s %.3e m" % (*k, v))
    return out
if __name__ == "__main__":
    run()
    for M, a in ((66.9, .66), (68.9, .69)): 
        o = run(M, a, verbose=False); print(M, a, o["prograde ring", "T", "equator"], o["prograde ring", "T/2", "equator"])
    # Sensitivity: forced early return at ringdown frequency for the least visible shape found (sawtooth C=1-2t/T)
    T, wq, mO = 267.85, 0.5254, 0.6725/1.7401
    from numpy import sqrt as S
    print("sawtooth |R_first(w)| = 1/|i(w-mOmega)T-1| at w_220~0.525/M: %.3f ; cycles (w-mO)T/2pi=%.2f" % (1/abs(1j*(wq-mO)*T-1), (wq-mO)*T/2/np.pi))
