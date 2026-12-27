"""Author's own check of the numbers in REFEREE-SOUND.md that PROOF.md now quotes.  Shares nothing with referee-sound-code/."""
import numpy as np
from sound_cone import g, amin, gl
G, c, Msun = 6.6743e-11, 299792458., 1.98841e30; yr = 3.156e7; trap = np.trapezoid
print("\n==== CHECKS OF THE REFEREE'S NUMBERS")
rng = np.random.default_rng(5); m = 2*10**6; worst = 0
for cs in (.01, .1, .5, .95, .999):
    k = 10**rng.uniform(-3, 4, m); w = k*np.where(rng.random(m) < .5, 10**rng.uniform(-3, 3, m), rng.choice([cs, 1.], m)*(1+rng.normal(size=m)*10**rng.uniform(-9, -1, m)))
    worst = max(worst, (abs(g(abs(w)+0j, k*k, 1., cs, 8))*(1+(1-cs*cs)*np.maximum(k, abs(w))**2)**4).max())
print(f"1. |g|/[1+(1-cs^2)a^2 max(k,w)^2]^-4: largest of 10^7 points {worst:.4f} (must not pass 1)")
p = rng.normal(size=(m, 2, 3)); k = np.linalg.norm(p, axis=2)*10**rng.uniform(-2, 2, (m, 2)); p *= (k/np.linalg.norm(p, axis=2))[:, :, None]; w = k*rng.uniform(-1, 1, (m, 2)); s = w.sum(1)**2-(p.sum(1)**2).sum(1)
print(f"2. two spacelike kicks: largest s/(4 k1 k2) = {(s/(4*k.prod(1))).max():.4f} (must not pass 1);  electrons, c_s = 0.1: |g1 g2| <= {(1+.99*(.65e-9/gl.hbc*510999)**2)**-8.:.0e}")
T = 1.8e-22
for R in (1e4, 1.2e4): print(f"3. star sin(x)/x, R = {R:.0f} m: next term equals the first at L = {(c*T*(R/np.pi)**2)**(1/3)*100:.2f} cm, a tenth at {(c*T/10*(R/np.pi)**2)**(1/3)*100:.2f} cm")
def rate(cs, a, v, rho=2.4e17):
    """drag/(speed), 1/s, by direct sum over directions with the FULL g for a Gaussian star of that mean density (a much smaller than the star)"""
    x = (np.arange(20000)+.5)/20000; q = 1e3*a; Im = g(v*x*1e-3+1e-15j, 1e-6, 1., cs, 8).imag/1e-3                 # k a = 1e-3
    return 4*np.pi*G*rho*a*(x*Im).mean()/(v*c)
F = lambda M: np.where(M > 1, (np.maximum(M*M-1, 0))**1.5/M**2, 0)/M
for cs, v in ((.01, .05), (.03, .05), (.1, .3)):
    print(f"4. drag rate, c_s = {cs}, v = {v}: direct {rate(cs, 1e-9, v):.3e}, referee's formula {4*np.pi*G*2.4e17/3*8e-9/c/cs*F(v/cs):.3e} per second")
mt = 2.8*G*Msun/c**3; eta = .25; f = np.geomspace(20, 200, 200001); v = (np.pi*mt*f)**(1/3); fd = 96/5*np.pi**(8/3)*(mt*eta**.6)**(5/3)*f**(11/3)
co = 6*np.pi*f/fd**2/(16/3*13/3/f**2); A = 25/65536/eta**2*mt*v**-13.; print(f"5. drag rate Gam looks like a line-of-sight pull A/c = {(co/A)[0]:.3f} to {(co/A)[-1]:.3f} Gam (phase of the drag integrated twice by hand)")
vb = (np.pi*mt*23)**(1/3)/2; cap = 4.5e-7*np.pi/32
print(f"6. strip.  Star speed at 23 Hz {vb:.3f} c.  A/c < 2.2e-6 per second (2302.09651, 90%);  Newton cap a < {cap*1e9:.0f} nm (68%)")
for cs in (.003, .01, .03, .1, .5, .99, .9999, .99998, .999999):
    a0 = amin(cs, 8)*gl.hbc; r = (co/A)[0]*rate(cs, 1e-9, vb)/1e-9 if cs < vb else 0; a1 = min(cap, 2.2e-6/r if r else 9)
    print(f"   c_s = {cs}: least a {a0*1e9:.3f} nm, largest {a1*1e9:.1f} nm ({'GW170817' if a1 < cap else 'Newton'}), room {a1/a0:.1f};  neutron star at speed 1.3 c_s halves in about {np.log(2)/max(rate(cs, a0, 1.3*cs), 1e-99)/yr if 1.3*cs < 1 else np.inf:.1f} years")
