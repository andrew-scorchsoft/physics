"""[referee] Fast particles, light, and heat, for the sound-cone law with least noise.
On-shell particle, T_ab = q_a q_b/E, spacelike p with w = k.v, x = w/k:
  average pull:  T.Tbar = m^4/(2E^2), so the loss through Im F falls as 1/E^2.
  noise, sum of squares in the 3-space at right angles to p, time axis = cosmic frame projected there:  N = (8 pi G/p^2)(2E^2(1-x^2)-m^2)^2/E^2.
  noise, sum of squares in the cosmic frame (the page's choice): N = (8 pi G/p^2) (E^2+q^2)^2/E^2.   Units eV."""
import numpy as np, sky
G = sky.G; m_ = 1/sky.HBC; Mpc = 3.0857e22*m_
mu, wm = np.polynomial.legendre.leggauss(400); th = (mu+1)*np.pi/4; wt = wm*np.pi/4
def rates(E, m, a, cs):
    """loss through Im F, |w|-weighted noise (an upper bound on loss), momentum spread rate <dk^2>/dt for both choices"""
    r = (m/E)**2; one_v2 = r; v = np.sqrt(1-r); k = np.geomspace(1e-5/a, 1e3/a, 700); lk = np.log(k[1]/k[0])
    y, wy = np.polynomial.legendre.leggauss(300); t = (y+1)/2*np.log(1/max(one_v2, 1e-30)+1)+0      # mu = 1-e, resolved near 1
    e = np.expm1(t)*max(one_v2, 1e-30); M = 1-np.minimum(e, 1); W = wy/2*np.log(1/max(one_v2, 1e-30)+1)*(e+max(one_v2, 1e-30))
    x = v*M; e1 = np.minimum(e, 1); q = one_v2+v*v*e1*(2-e1); S = lambda f: (f*W[:, None]*k[None]*lk).sum()
    X, K, Q = x[:, None], k[None], q[:, None]; g = ((1+a*K*np.sqrt(Q))*(1+a*K*np.where(X < cs, np.sqrt(np.maximum(1-(X/cs)**2, 0)), -1j*np.sqrt(np.maximum((X/cs)**2-1, 0)))))**-8.; ph = 2*2*np.pi*K**2/(2*np.pi)**3*8*np.pi*G/(K*K*Q)
    A = (E*E*2*Q-m*m)**2/E**2; Bc = (E*E+E*E-m*m)**2/E**2
    return S(ph*g.imag*X*K)*m**4/2/E**2, S(ph*abs(g)*X*K*A)/1, S(ph*abs(g)*K*K*A), S(ph*abs(g)*K*K*Bc), S(ph*abs(g)*A)
if __name__ == "__main__":
    P = [("proton, 10^20 eV, 100 Mpc", 1e20, .938e9, 100*Mpc), ("iron, 10^20 eV, 100 Mpc", 1e20, 52e9, 100*Mpc), ("neutrino, 10^15 eV, 1 Gpc", 1e15, .05, 1e3*Mpc), ("electron, 10^12 eV, 1 kpc", 1e12, .511e6, 1e-3*Mpc),
         ("LHC proton, 6.8 TeV, 10 hours", 6.8e12, .938e9, 3.6e4/sky.HB), ("LEP electron, 104 GeV, 10 hours", 1.04e11, .511e6, 3.6e4/sky.HB), ("light, 1 eV, 3 Gpc", 1., 1e-12, 3e3*Mpc)]
    for a, cs in ((6.5e-10, .1), (2.6e-9, .5), (6.6e-11, .01)):
        print(f"a = {a} m, c_s = {cs}")
        for n, E, m, L in P:
            f, l, s, sc, num = rates(E, m, a*m_, cs); print(f"   {n:34s} lost by the average: {f*L/E:8.1e}   noise, at most: {l*L/E:8.1e} of its energy   kicks: {num*L:.1e}"+(f"   turned by {np.sqrt(s*L)/E:.1e} rad ({np.sqrt(sc*L)/E:.1e} with the cosmic-frame sum)" if num*L > 1 else "   (almost never kicked)")+f"")
    print("HEAT of slow matter: (hbar G) (5/(3 pi)) int k^2 (1+ak)^-16 dk per kg, and the Diosi-Penrose size with the same heat")
    for a in (2e-11, 6.6e-11, 6.5e-10, 2.6e-9):
        I = 2/(2730*a**3); q = 1.0546e-34*6.6743e-11*5/(3*np.pi)*I; print(f"   a = {a:.1e} m: {q:.1e} W/kg, R0 = {(1.0546e-34*6.6743e-11/(4*np.sqrt(np.pi)*q))**(1/3):.1e} m;  1.4 solar masses: {q*2.8e30:.0e} W")
    print("NOISE ON THE LIGHT CONE: int |1/p^2| dw across w = k, resolved to 1/time: 2 ln(k t)/2k.  ln(k t) for 100 Hz over 13.8 Gyr = %.0f" % np.log(628*4.35e17))
