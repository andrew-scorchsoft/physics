"""Single points at rest, one switch: exact incoherent part of the noise from Mecke's formula, no sprinkling.
This is the 'one inserted point twice' term (D^2/rho) int E k_b^2 E k_a^2 d4z over z before the switch,
with d4z = (pi r/tau) ds1 ds2. Signal yardstick: free-wave amplitude 2^(1/4)/(4 pi) sqrt(2/pi) T^-1.5."""
import numpy as np
from scipy.special import gammaln
from modes import f
def m2(s, mu, rho):  # E k(N)^2 at tau^2=s
    lam = np.pi*rho*s*s/24; A = np.sqrt(rho)/(2*np.pi*np.sqrt(6)); n = np.arange(0, 400.); k = -f(n, mu, rho); k[0] += A; out = np.zeros_like(s)
    lo = lam < 200; L = lam[lo][:, None]; P = np.exp(n*np.log(np.maximum(L, 1e-300))-L-gammaln(n+1)); out[lo] = P@k**2
    L = lam[~lo][:, None]; x = np.arange(-8, 8.01, .25); nn = L+np.sqrt(L)*x; W = np.exp(-x*x/2); out[~lo] = (W*f(nn, mu, rho)**2).sum(1)/W.sum(); return out
X, Wq = np.polynomial.legendre.leggauss(600)
def grid(S):  # tau-type variable u: s=u^2, dense near 0
    v = (X+1)/2*S**.25; return v**4, Wq/2*S**.25*4*v**3
def V3(T, ts, rho, a=1., b=2.):
    s1, w1 = grid(T*T); s2, w2 = grid(T*T); A = m2(s1, a, rho); B = m2(s2, b, rho)
    t = (T*T+s1[:, None]-s2[None])/(2*T); r2 = t*t-s1[:, None]; ok = (t < ts) & (r2 > 0) & (t > 0)
    return (b-a)**2/rho*np.einsum('i,j,ij', w1*A, w2*B, np.where(ok, np.pi*np.sqrt(np.maximum(r2, 0))/T, 0))
if __name__ == '__main__':
    print("rms from this term alone; leading light-cone value D/sqrt(192 pi^3) =", 1/np.sqrt(192*np.pi**3))
    for rho in (1, 4, 16, 256, 4096):
        for T in (12, 20, 28, 40, 80, 160):
            y = 2**.25/(4*np.pi)*np.sqrt(2/np.pi)*T**-1.5
            print(f"rho={rho:5d} T={T:4d}  switch at T/2: {np.sqrt(V3(T,T/2,rho)):.5f} ratio {np.sqrt(V3(T,T/2,rho))/y:8.2f} | at 0.75T: {np.sqrt(V3(T,.75*T,rho)):.5f} ratio {np.sqrt(V3(T,.75*T,rho))/y:8.2f} | at t=6: {np.sqrt(V3(T,6,rho)):.6f} ratio {np.sqrt(V3(T,6,rho))/y:7.3f}", flush=True)
