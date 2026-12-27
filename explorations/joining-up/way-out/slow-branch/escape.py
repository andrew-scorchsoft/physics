"""Does 'the leading form holds down to 1 mm' do real work in section 4(d)?  Yes: this law has NO leading drag at any speed, is never above 1, keeps the sky dark
and changes Newton's law at 1 mm by almost nothing.  It still brakes fast things, at next order (small bodies), as the finite-scale identity says it must.
   g = [1 - e + e/(1+D Z1)] [1 + a Zc D Z1/(1+D Z1)]^-n [1 + a Z1]^-n,   Zc = sqrt(k^2 - w^2/c^2), Z1 = sqrt(k^2-w^2), Re >= 0
Also: what the hidden drag costs real things (part 2)."""
import numpy as np, floor as F
from scipy.integrate import quad
HBC = F.HBC; pi = np.pi
def Z(c, w, k): r = np.sqrt((w/c)**2-k*k+0j); return -1j*r*np.where(r.imag >= 0, 1, -1)
def g(w, k, a, c, e, D, n=8):
    z1 = Z(1., w, k); q = D*z1/(1+D*z1); return (1-e+e/(1+D*z1))*(1+a*Z(c, w, k)*q)**-float(n)*(1+a*z1)**-float(n)
if __name__ == "__main__":
    m = 1/HBC; rng = np.random.default_rng(3); c, a, D, e = .9, 1.5e-8*m, 1e4*m, 1e-5
    print(f"c = {c}, a = {a/m:.1e} m, D = {D/m:.0e} m, e = {e}: leading form is {e*D/m+8*a/m:.2f} m x Z(1), so no leading drag")
    # causality: 1 + a Zc q must not vanish in the tube; size: |g| <= 1 at real momenta
    w = np.exp(rng.uniform(np.log(1e-4/D), np.log(1e4/a), 4000000)); k = w*np.exp(rng.normal(size=w.size)*rng.choice([.001, .1, 1, 5], w.size))
    G = np.abs(g(w*(1+0j)+1e-14j*w, k+0j, a, c, e, D)); print(f"   largest |g| - 1 at 4e6 real momenta: {(G-1).max():.1e}")
    s = np.exp(rng.uniform(np.log(1e-4/D), np.log(1e4/a), 2000000)); ww = s*(rng.normal(size=s.size)*3+1j); kk = s*(rng.normal(size=s.size)*3+1j*rng.uniform(-1, 1, s.size))
    z1 = -1j*np.sqrt(ww-kk)*np.sqrt(ww+kk); zc = -1j*np.sqrt(ww/c-kk)*np.sqrt(ww/c+kk); B = 1+a*zc*D*z1/(1+D*z1)
    print(f"   in the tube, 2e6 points: least |1+a Zc q| = {np.abs(B).min():.3f}, largest |g| - 1 = {(np.abs((1-e+e/(1+D*z1))*B**-8.*(1+a*z1)**-8.)-1).max():.1e}")
    for x in (.5, .95):
        for kap in (1e-3/D, 1e-6/D): print(f"   Im g/k at speed {x}, k = {kap*D:.0e}/D: {g(x*kap+1e-14j*kap, kap+0j, a, c, e, D).imag/kap/m:+.1e} m (leading coefficient {e*D/m:.2f} m)")
    print(f"   Im g/k at speed 0.95, k = 1/mm: {(g(.95*1e3/m*(1+0j), 1e3/m+0j, a, c, e, D)).imag/(1e3/m)/m:+.1e} m: the drag is there, for small things")
    r = np.array([1e-3, 52e-6, .1])*m
    print("   Newton at rest, 1-g(0,k) at 1/k = 10 cm, 1 mm, 52 um:", [f"{1-g(1e-20j, 1/L+0j, a, c, e, D).real:.4e}" for L in (.1*m, 1e-3*m, 52e-6*m)], "(1e-5 of it is a change of G)")
    F.glow(c, a, 8, 8); out = []
    for (w, K) in F.CACHE:
        s1 = -1j*w/F.gU; q = D*s1/(1+D*s1); gg = (1-e+e/(1+D*s1))*(1-1j*a*w*np.sqrt(1/c**2-1+F.gU**-2.)*q)**-8.*(1+a*s1)**-8.; out.append(((np.abs(gg)+gg.imag)*K).sum())
    print(f"   glow over the measured sky, worst photon energy: {max(out):.2f} (must be < 1)")
    print("Things faster than c, hidden drag at c = 0.99, 0.9999 (n = 8,8; a = 44 nm, the most that Newton allows).  Power = (2 G m^4/(pi E^2 v)) int k dk int_c^v dx x Im g/(1-x^2)")
    a = 44e-9*m
    for c in (.99, .9999):
        for nm, mass, E, dist in (("proton 1e20 eV, 100 Mpc", 938e6, 1e20, 3.1e24), ("LHC proton, 10 h", 938e6, 6.8e12, 1.08e13), ("electron 1 TeV, 1 kpc", .511e6, 1e12, 3.1e19), ("electron 100 MeV in a neutron star, 1e10 yr", .511e6, 1e8, 9.5e25)):
            om = (mass/E)**2/2                                     # 1-v; x = 1-u
            u = np.exp(np.linspace(np.log(om), np.log(1-c), 400)); K = np.exp(np.linspace(np.log(1e-6/a), np.log(1e5/a), 500))[:, None]
            zc = -1j*K*np.sqrt(((1-u)/c)**2-1); z1 = K*np.sqrt(u*(2-u)); G = ((1+a*zc)*(1+a*z1))**-8.
            I = (np.abs(G.imag)*(1-u)/(u*(2-u))*u*K**2*(np.log(K[1, 0]/K[0, 0])*np.log(u[1]/u[0]))).sum(); P = 2*F.G*mass**4/(pi*E**2)*I if om < 1-c else 0
            print(f"   c = {c}: {nm}: at most {P*dist*m/E:.0e} of its energy")
