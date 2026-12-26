"""Referee's own numbers for the blur claim, written before opening the folder's other files.
Loss exponent for two paths: K (alpha-beta) int d3x (m1-m2)^2, K = 8 pi^2 G^2/c^3.
Exact consequence for ANY body, state and internal motion (free of outside forces):
  d<P_x^2>/dt = 2 hbar^2 K (alpha-beta) <int (d m/dx)^2>,
because i[P_x, m(x)] = hbar dm/dx. A blur multiplies each k by R^2/N."""
import numpy as np
from scipy.integrate import quad
G, c, hb, kB, u = 6.6743e-11, 2.99792458e8, 1.054571817e-34, 1.380649e-23, 1.66053907e-27
pi = np.pi
K = 8*pi**2*G**2/c**3
H0 = 67.9e3/3.0857e22
DLIGO = 12*pi**2*7.5e-10*(H0/(2*pi*25))**3          # 1/alpha, uniform prior
TIE = 2/3                                            # alpha-beta >= TIE*alpha
A = TIE/DLIGO
print("K = %.4e, LIGO D < %.3e, alpha-beta > %.3e" % (K, DLIGO, A))

# --- Pathfinder: S = one-sided PSD of the difference of two cubes = 2 * 4 hbar^2 K A I / M^2
Lc, M, SLIM = 0.046, 1.928, (1.74e-15)**2
rho = M/Lc**3
S = lambda I, A=A: 8*hb**2*K*A*I/M**2
print("\nPATHFINDER, no blur: S/limit at LIGO's largest noise (= how much more noise is needed)")
for name, m, rms in (("Au nuclei, rms 5.4 fm", 197*u, 5.4e-15), ("Pt nuclei, rms 5.4 fm", 195*u, 5.4e-15)):
    s = rms/np.sqrt(3)
    I = M/m * m**2/(2*s**2*(4*pi)**1.5*s**3)
    print("  %-26s %.2e  = 10^%.1f" % (name, S(I)/SLIM, np.log10(S(I)/SLIM)))
for w in (1e-10, 3e-10):
    I = 2*Lc**2*rho**2/(2*np.sqrt(pi)*w)
    print("  uniform jelly, faces %.0e m   %.2e" % (w, S(I)/SLIM))
I = 12*M**2/Lc**5                                    # least int (dm/dx)^2 for mass M kept in the cube
print("  anywhere inside the cube     %.2e  (no contradiction: the bound is empty)" % (S(I)/SLIM))

# --- energy in waves today
Om, OL, Or = 0.31, 0.69, 9e-5
F = quad(lambda a: a**3/np.sqrt(Om*a**-3+Or*a**-4+OL), 0, 1)[0]     # int a^4 H0 dt
rhoc = 3*H0**2/(8*pi*G); OLIM = 0.30
Qk = lambda D, I2: D*c**3/(16*pi**3*G)*I2             # kg/m3/s, I2 = int N k^2 dk
Omega = lambda D, I2: Qk(D, I2)*F/H0/rhoc
print("\nint a^4 H0 dt = %.4f; sharp cut-off at Omega=%.2f, D=1e-71: l = %.0f m" %
      (F, OLIM, (Omega(1e-71, 1/3)/OLIM)**(1/3)))

# --- sodium
Mna, smax, Tf, LOSS = 172e3*u, 107e-9, 12.3e-3, 0.34
R = (3*Mna/(4*pi*980))**(1/3)
ball = lambda x: 3*(np.sin(x)-x*np.cos(x))/x**3 if x > 1e-3 else 1-x*x/10
def sinc_av(x):                                      # mean over the flight of 2(1-sin(ks)/(ks)), s = 0..smax
    if x < 1e-2: return x*x/9
    from scipy.special import sici
    return 2*(1-sici(x)[0]/x)
Wna = lambda k: k*k/(2*pi**2)*Mna**2*ball(k*R)**2*sinc_av(k*smax)     # loss = K A T int Wna R^2/N dk

# --- Pathfinder weight: int d3k/(2pi)^3 k_x^2 |m|^2, angle by angle
nu, wu = np.polynomial.legendre.leggauss(400)
def Wlpf(k, n=400):
    if k*Lc > 300: return 2*rho**2*Lc**2/pi
    mu = nu; ph = (nu+1)*pi/4; wp = wu*pi/4*4
    st = np.sqrt(1-mu**2); j = lambda q: np.sinc(q*Lc/2/pi)**2
    f = (k*mu)**2*j(k*mu)
    g = np.array([(wp*j(k*x*np.cos(ph))*j(k*x*np.sin(ph))).sum() for x in st])
    return k*k/(2*pi)**3*M**2*(wu*f*g).sum()

if __name__ == "__main__":
    print("\nGAUSSIAN BLUR of each body, R = g^2, N = R, so R^2/N = exp(-k^2 l^2)")
    for l in (1e-6, 1e-5, 3.7e-5):
        f = lambda k: Wna(k)*np.exp(-k*k*l*l)
        Lna = K*Tf*quad(f, 0, 12/l, limit=400)[0]    # times (alpha-beta)
        Dna = TIE*Lna/LOSS
        Ix = rho**2*(2/(2*np.sqrt(pi)*l))*(Lc-2*l/np.sqrt(pi))**2
        Dlp = TIE*8*hb**2*K*Ix/M**2/SLIM
        I2 = np.sqrt(pi)/4/l**3
        print("  l=%4.0f um  sodium D>%.2e excess 10^%.2f | Pathfinder D>%.2e excess 10^%.2f | LIGO allows %.1e" % (
            l*1e6, Dna, np.log10(Omega(Dna, I2)/OLIM), Dlp, np.log10(Omega(Dlp, I2)/OLIM), DLIGO))
    print("  self-consistent expansion with that source, H/H0 = (2 pi G Q/3)^(1/3)/H0:",
          ["%.1e" % ((2*pi*G*Qk(D, np.sqrt(pi)/4/3.7e-5**3)/3)**(1/3)/H0) for D in (Dna, Dlp)])

    print("\nBEST SHAPES. For given R the best N is proportional to R sqrt(W)/k, and the energy is")
    print("at least C (int k R sqrt(W) dk)^2. R = 1 up to k1, 0 above:")
    ks = np.logspace(0, 6, 1500); wl = np.array([Wlpf(k) for k in ks]); wn = np.array([Wna(k) for k in ks])
    print("  check: Porod weight/numeric at k=5000: %.3f" % (Wlpf(5000)/(2*rho**2*Lc**2/pi)))
    def least(Rk):
        t = lambda y: np.sum(.5*(y[1:]+y[:-1])*np.diff(ks))
        a = TIE*K*Tf/LOSS*t(ks*Rk*np.sqrt(wn))**2; b = TIE*8*hb**2*K/M**2/SLIM*t(ks*Rk*np.sqrt(wl))**2
        return [np.log10(Omega(x, 1.)/OLIM) for x in (a, b)]
    for k1 in (1/52e-6, 1/37e-6, 2/52e-6): print("  k1 = %6.0f /m   sodium 10^%.2f  Pathfinder 10^%.2f" % (k1, *least(ks < k1)))
    print("  R = exp(-k^2 l^2), l=37 um, best N: sodium 10^%.2f  Pathfinder 10^%.2f" % tuple(least(np.exp(-(ks*3.7e-5)**2))))
    print("  R = 1/(1+k^2 l^2), l=38.6 um, best N, k<1e6: sodium 10^%.2f  Pathfinder 10^%.2f" % tuple(least(1/(1+(ks*3.86e-5)**2))))
