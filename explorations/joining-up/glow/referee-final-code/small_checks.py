"""Final referee, check 4.  Short checks.
A. The contact term.  With L = -(1/2) chi^2 (1+phi)^2, noise xi that enters as xi T[phi] (decoherence) has no xi^2 contact term, so the
   two-kick amplitude is not the same for the record's noise M and for D.  Exact 2x2 mode evolution, second order in the kicks.
B. Tuned case, order G: least of [(|F2|-Im F2) R2 + (|F0|-Im F0) R0]/|F2| over the phase of F2, against 2 min(R2, 2 r^2 R0).
C. R2 and R0 from the pair vertex, against (s-4)^2/6 and (4-bs)^2/12.
Run: python small_checks.py   (5 s)"""
import numpy as np
# A: chi'' + (W0^2 + e(t)) chi = 0 for one pair mode; e = (1+phi)^2-1 for record noise, e = 2 xi for D noise.
def pair_amp(e, om, T=60., n=6000):
    h = T/n; t = np.linspace(0, T, n+1); y = np.array([1/np.sqrt(2*om), -1j*np.sqrt(om/2)])
    A = lambda s: np.array([[0, 1], [-(om*om+e(s)), 0]])
    for s in t[:-1]:
        k1 = A(s)@y; k2 = A(s+h/2)@(y+h/2*k1); k3 = A(s+h/2)@(y+h/2*k2); k4 = A(s+h)@(y+h*k3); y = y+h/6*(k1+2*k2+2*k3+k4)
    return y[0]*np.sqrt(om/2)-1j*y[1]/np.sqrt(2*om)                    # negative-frequency part, up to a phase
om, eps = 1.3, 2e-3; env = lambda s: np.exp(-(s-30)**2/60)
f = lambda s: eps*env(s)*np.cos(om*s)                                   # two kicks of frequency om make 2 om, no first-order pairs
rec, dec = (abs(pair_amp(lambda s: 2*f(s)+c*f(s)**2, om)) for c in (1, 0))
r = 0-om                                                                # line between two kicks with no wavenumber: frequency 0
X0 = 4/(om*om-(om-om)**2)*2; print("A. pairs from two equal kicks at rest: record noise / D noise =", round(rec/dec, 4), "  expected (X0-2)/X0 =", round((X0-2)/X0, 4))
rng = np.random.default_rng(1); worst = 9
for _ in range(2000):
    b = rng.uniform(-6, 3); s = 4+10**rng.uniform(-3, 2); R2 = (s-4)**2/6; R0 = (4-b*s)**2/12; r2 = ((s-4)/(4-b*s))**2
    ph = np.exp(1j*np.linspace(0, 2*np.pi, 721)); F2, F0 = ph, -2*r2*ph
    v = ((abs(F2)-F2.imag)*R2+(abs(F0)-F0.imag)*R0).min(); worst = min(worst, v/(2*min(R2, 2*r2*R0)))
print("B. least value / bound:", worst, "  (R2 / 2 r^2 R0 is always", round(float(R2/(2*r2*R0)), 6), ": the two are equal, so the sum is 2|F2| R2 at EVERY phase)")
for a in (1., 1/3, -1.):
    s = 7.3; q2 = s/4-1; n = np.array([0, 0, 1.]); V = 2*q2*np.outer(n, n)-a/2*s*np.eye(3); t = np.trace(V); b = 1-3*a
    print(f"C. a={a:.2f}: {np.sum(V*V)-t*t/3:.6f} {(s-4)**2/6:.6f}   {t*t/3:.6f} {(4-b*s)**2/12:.6f}")
