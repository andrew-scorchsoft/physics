"""Referee stress test of PROOF.md theorem 3 (72 degrees) and theorem 4. Run: python ref_theorem3.py (about 30 s)"""
import numpy as np
r2 = 2**.5
# (a) the single-wave bound b(s, phi, e) on a dense grid, minimising over all e <= exp(-s)
def smallest(tan):
    m = 9
    for s in np.geomspace(1e-3, 30, 1500):
        phi = np.linspace(0, tan*s, 600)
        c = (np.cosh(s)*np.cos(phi) - 1)/(np.cosh(s) - np.cos(phi) + 1e-300)
        e = np.exp(-s)*np.linspace(1e-6, 1, 300)[:, None]
        m = min(m, np.nanmin((2*(1 + e*c)/(1 - e*e))[:, 1:]))
    return m
for deg in (0, 45, 70, 72, 72.1, 72.3, 75):
    print("angle %.1f: smallest b = %.4f (need 1.4142)" % (deg, smallest(np.tan(np.radians(deg)))))
# (b) real non-negative striped plates (zero thickness, bars of width duty*period), one mirror-symmetric
# sheet per body, unequal stripes and shifts allowed; the worst case for the theorem is touching sheets.
rng = np.random.default_rng(7)
n = np.arange(1, 3001)
def G(D, phi, s):                     # D, phi, s: pairs (duty, sideways phase, axial shift times 2 pi/period)
    f = [np.sinc(n*d) for d in D]     # Fourier weight of a bar grating relative to its mean density 1
    # wave 0 is the uniform sheet: energy kernel -|z| gives s for each body, zero for the cross term
    E = [S/2 + np.sum(F*F/n*(1 - np.exp(-n*S)*np.cos(n*p))) for F, p, S in zip(f, phi, s)]
    top = np.exp(-n*s[0]) - np.exp(1j*n*phi[0])     # field of body 1 at its upper face
    bot = np.exp(1j*n*phi[1]) - np.exp(-n*s[1])     # field of body 2 at its lower face
    x = f[0]*f[1]/n*top*bot
    return np.sqrt(E[0]*E[1])/abs(np.sum(x.real)/2)
# planted check against the author's exploratory extremum (79.11 degrees at these values, G = sqrt 2)
print("author's striped extremum: G = %.4f" % G((.01, .01), (.0735029934, -.0735029934), (.0141421209, .0141421209)))
for lab, lim in (("up to 72 degrees", 72), ("up to 89 degrees", 89)):
    lo = (99,)
    for i in range(40000):
        same = i % 2
        an = np.radians(lim*rng.uniform(.8, 1, 2)); s = 10**rng.uniform(-3, 0, 2); d = 10**rng.uniform(-3, -.3, 2)
        if same: an[1], s[1], d[1] = an[0], s[0], d[0]
        p = s*np.tan(an)*np.array([1, -1 if rng.random() < .5 else 1])
        lo = min(lo, (G(d, p, s), *np.degrees(an), *s, *d))
    print("striped plates", lab, "smallest G = %.4f" % lo[0], "at", np.round(lo[1:], 3))
