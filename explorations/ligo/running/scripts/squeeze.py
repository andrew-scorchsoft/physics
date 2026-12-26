"""What noise of any strength N(w,k) must do: heat copper, lift carbon-12 (section 0), or fill space with waves (sections 1, 2).

Units: SI. T/c^2 is written as a mass density. N(w,k) is the noise strength in the waves (1/alpha in the plain theory).
  loss of coherence at each (w,k)  >=  K |dT|^2 / N,       K = 8 pi^2 G^2/c^3    (complete positivity, see PROOF.md)
  wave energy over critical, q      =   B (t/t_H) * integral of k^2 <N>_k dk,     B = R_H^3/(6 pi^2)
<N>_k is N averaged over the line shape F_t(w - ck) that a run of length t allows. Limit: q <= 3.58 (classical/scripts/fit.py)."""
import numpy as np
from scipy.integrate import quad
from scipy.special import loggamma

G, c, hbar, kB = 6.67430e-11, 2.99792458e8, 1.054571817e-34, 1.380649e-23
H0 = 67.9e3/3.0856775814913673e22
tH, RH = 1/H0, c/H0
me, mN, eV, a0 = 9.1093837e-31, 1.67377e-27, 1.602176634e-19, 5.29177211e-11
K, B, QMAX = 8*np.pi**2*G**2/c**3, RH**3/(6*np.pi**2), 3.58
MeV, fm, mu = 1e6*eV, 1e-15, 1.66053907e-27
V_CMB = 369.8e3                        # m/s, our speed through the microwave background
COPPER = 1e-10                         # W/kg. Ten times what 2109.14980 quotes (10 pW/kg)


# ---- 0. no waves: noise + loss >= hbar |response| at every w and k, which is 4 pi hbar G/k^2 for Newton's pull ----
CU_CHARGE_RMS = {63: 3.8823*fm, 65: 3.9022*fm}   # IAEA table of charge radii, www-nds.iaea.org/radii/charge_radii.csv
CU_PROTONS = {"63Cu": (4.315*fm, .494*fm), "65Cu": (4.351*fm, .491*fm), "63Cu, widest": (4.162*fm, .570*fm),
              "65Cu, widest": (4.154*fm, .599*fm)}                # Fermi fits (half radius, softness) in 2505.04876

def heat_within(a, share=1.):
    """Least W/kg if at least this share of each nucleus's mass lies within a of its centre. Heat = 2 pi hbar G int m^2/M."""
    return share**2*1.5*hbar*G/a**3

def heat_rms(s):
    """Least W/kg if the mass has rms radius s, no edge assumed. Best layout: 1 - r^2/R^2, R^2 = 7 s^2/3."""
    return 15*hbar*G/(7*(7/3)**1.5*s**3)

def fermi(cc, z):
    """Fermi shape: (W/kg on the floor, share of mass beyond 6 fm, rms radius)."""
    r = np.linspace(0, 25*fm, 25001); m = 1/(1 + np.exp((r - cc)/z)); I = lambda f: np.trapezoid(f*r*r, r)
    M = 4*np.pi*I(m)
    return 2*np.pi*hbar*G*4*np.pi*I(m*m)/M**2, I(m*(r > 6*fm))/I(m), np.sqrt(I(m*r*r)/I(m))

C12_BE2, C12_W = 0.00397e4*fm**4, 4.43891*MeV/hbar                # 1312.5975, 0 -> 2 upwards
BOREXINO = 1329/(488*86400*1e8/120.19*9*6.02214e23)               # 0808.2868: every count above 3 MeV after muon and position cuts

def carbon_floor(a=4*fm):
    """Least rate per second into the 4.44 MeV state, for any shape of the transition inside a."""
    return G/hbar*4*np.pi/5*(2*mu)**2*C12_BE2/a**5


# ---- 1. waves and still fields share N(k) ----
def layout_const():
    """J >= layout_const()/a^4 for J = int k^3 s(k) dk, any mass density >= 0 inside radius a (s = rms form factor)."""
    t = np.linspace(0.5, 2.5, 200001)
    f = np.min(np.exp(t/2)/(t*t*(1 - t/3)))
    return 2*np.pi**2/((2*np.pi)**1.5*np.exp(-0.5)/3*f)

def q_shared(a, limit=COPPER, tie=2/3):
    """Least wave energy over critical, for any N(k) shared by all parts. tie: least (alpha - beta)/alpha."""
    return B*hbar**2*K*tie/(2*np.pi**2)*(layout_const()/a**4)**2/limit

def q_moving(a, v=V_CMB, limit=COPPER):
    """The same when only the wave part's N(k) is used: matter moving at v has a wave-type stress rho v v."""
    return q_shared(a, limit, 1.0)*4/15*(v/c)**4


# ---- 2. excitation of matter by the wave part ----
def g_hydrogenic(Z):
    """d|Q|^2/dw for 1s -> continuum d, per electron. Q is the traceless mass quadrupole. Returns (g, w_min)."""
    a, Ry = a0/Z, 13.605693*eV*Z*Z
    def g(w):
        E = w*hbar/Ry - 1
        if E <= 0: return 0.
        x = np.sqrt(E)                                      # momentum in units of 1/a
        lnC = 2*np.log(2) + (np.pi/2)/x + loggamma(3 - 1j/x).real - np.log(120)       # radial wave ~ C r^2 e^{-ixr} 1F1
        # integral of R_1s r^4 R_x, R_1s = 2 e^{-r}, R_x = sqrt(2/pi) x C (x r)^2 e^{-ixr} 1F1(3+i/x, 6, 2ixr), per unit x
        I = coulomb_I(x)
        R = np.sqrt(2/np.pi)*x*np.exp(lnC)*x*x*2*I
        return me**2*a**4*(2/3)*R*R*hbar/(Ry*2*x)            # dx/dw
    return g, Ry/hbar

def coulomb_I(x):
    """integral of r^6 e^{-(1+ix)r} 1F1(3 + i/x, 6, 2ixr) dr = 6!/(1+ix)^7 2F1(3+i/x, 7; 6; z), z = 2ix/(1+ix)."""
    s, al, z = 1 + 1j*x, 3 + 1j/x, 2j*x/(1 + 1j*x)
    # 2F1(al,7;6;z) = (1-z)^(-al-1) 2F1(6-al,-1;6;z)
    F = np.exp((-al - 1)*np.log(1 - z))*(1 - (6 - al)*z/6)
    return (720/s**7*F).real

def g_deuteron():
    """Zero-range deuteron -> free n + p in a d wave. Leaves out the finite range, which would raise it."""
    mu, Eb = mN/2, 2.2246e6*eV
    kap = np.sqrt(2*mu*Eb)/hbar
    def g(w):
        E = hbar*w - Eb
        if E <= 0: return 0.
        p = np.sqrt(2*mu*E)/hbar
        I = np.sqrt(2*kap)*8*p*p/(kap*kap + p*p)**3          # integral of sqrt(2 kap) e^{-kap r} r^3 j2(pr) dr
        R = np.sqrt(2/np.pi)*p*I
        return mu**2*(2/3)*R*R*mu/(hbar*p)                   # dp/dw = mu/(hbar p)
    return g, Eb/hbar

def least_q_dip(g, wlo, whi, rate, delta):
    """Least q if N(w,k) may be anything outside |k - w/c| < delta w/c, and doesn't vary with k inside it."""
    J = quad(lambda y: np.exp(5.5*y)*np.sqrt(g(c*np.exp(y))), np.log(wlo/c), np.log(whi/c), limit=400)[0]
    return B*K*delta*c/(5*np.pi**2)*J**2/rate

def sinc_abs(U):
    """integral from -U to U of |sin s/s| ds"""
    U = np.asarray(U, float); n = 200
    head = sum(quad(lambda s: abs(np.sin(s)/s), j*np.pi, (j + 1)*np.pi)[0] for j in range(n))
    return 2*(head + (2/np.pi)*np.log(U/(n*np.pi)))

def least_q_any(g, wlo, whi, rate, t=tH):
    """Least q for ANY N(w,k) >= 0, however sharp its features, after the noise has run for time t."""
    L = sinc_abs(wlo*t/4)
    Jt = np.sqrt(t/(2*np.pi))*(2/t)*L/c                      # integral of sqrt(F_t) dk across the light cone
    J = quad(lambda y: np.exp(5*y)*c*np.sqrt(g(c*np.exp(y))), np.log(wlo/c), np.log(whi/c), limit=400)[0]
    return B*(t/tH)*K/(10*np.pi**2)*(0.5**2*J*Jt)**2/rate    # k > w/2c inside the line: k^2 >= (w/2c)^2 (weakens the bound)

def gr_emission(g, wlo, whi):
    """GR's spontaneous emission strength (2G/5 hbar) int (w/c)^5 g dw. Noise up-rate = (loss kernel) - half of this."""
    return 2*G/(5*hbar)*quad(lambda y: np.exp(6*y)*c*g(c*np.exp(y)), np.log(wlo/c), np.log(whi/c), limit=400)[0]

def loss_ceiling(g, wlo, whi, rate):
    """Most the loss kernel can sum to if spontaneous excitation is below `rate`."""
    return rate + gr_emission(g, wlo, whi)/2

def least_rate(g, wlo, whi, delta):
    """Least excitation rate if nothing is assumed about wave energy, but matter feels the whole noisy metric in the usual
    way: total noise >= |response|. Counts only delta < |k c/w - 1| < 1, where the response is real."""
    I = quad(lambda y: np.exp(3*y)/abs(1 - np.exp(2*y)), np.log(1e-9), np.log(1 - delta))[0] \
      + quad(lambda y: np.exp(3*y)/abs(1 - np.exp(2*y)), np.log(1 + delta), np.log(2))[0]
    A = gr_emission(g, wlo, whi)
    return A*I/np.pi, A

def least_friction(g, lo, hi, rate, any_noise=True):
    """Extra downward rate that would let ground states sit still: Down - Up >= 2 x product/QMAX."""
    X = least_q_any(g, lo, hi, rate) if any_noise else least_q_dip(g, lo, hi, rate, .5)
    return 2*X*rate/QMAX

def h2_line(delta=0.5, heat=1e-34, T=510.):
    """Hydrogen molecules J = 0 -> 2 at 28 micrometres, in cold dark clouds. heat: W per molecule. One e-fold of k, N level in it."""
    w = kB*T/hbar; u = w/c; Q2 = (2/3)*(1.67262e-27/2*(0.7414e-10)**2)**2
    return 1/u, B*K/(5*np.pi**2)*delta*u**10*Q2/(heat/(hbar*w))


def least_blur(felt=False):
    """Gaussian blur that lets the 28 micrometre line through. felt: count only the noise that blurred matter feels."""
    x, q = h2_line()
    return x*np.sqrt(np.log(q/QMAX)/(2 if felt else 1))


# measured limits on spontaneous excitation, per second per electron or nucleus
HYDROGEN = 1e-16                                             # diffuse clouds: cosmic rays ionise at 1.7 to 10.6e-16 (1111.6936). 1e-15 is safer
XENON = 1e4/(1000/0.131293*6.02214e23)/3.156e7/2             # 10^4 events per tonne-year, two K electrons per atom
DEUTERON = 3961/(0.70e3*(2/3)*1e29*254.2*86400)              # every neutron SNO counted (quant-ph/0411019): 3361 + 2 x 300

SYSTEMS = {
    "hydrogen, 14 to 1,000 eV": (g_hydrogenic(1), 14*eV/hbar, 1000*eV/hbar, HYDROGEN),
    "hydrogen, 14 to 100 eV": (g_hydrogenic(1), 14*eV/hbar, 100*eV/hbar, HYDROGEN),
    "xenon K shell, 41 to 60 keV": (g_hydrogenic(54), 41e3*eV/hbar, 60e3*eV/hbar, XENON),
    "deuteron, 2.3 to 10 MeV": (g_deuteron(), 2.3e6*eV/hbar, 10e6*eV/hbar, DEUTERON),
}

def excess(g, lo, hi, rate):
    """log10 of least q over the limit: dip of half-width 0.5, of 1e-6, any N at all, any N running for one second only"""
    r = loss_ceiling(g, lo, hi, rate)
    return [np.log10(x/QMAX) for x in (least_q_dip(g, lo, hi, r, .5), least_q_dip(g, lo, hi, r, 1e-6),
                                       least_q_any(g, lo, hi, r), least_q_any(g, lo, hi, r, 1.))]

def dp_floor(limit=COPPER):
    """Least width R0 (as in 2109.14980) that keeps gravity's own least noise under the copper limit. Any noise, no waves."""
    return (hbar*G/(4*np.sqrt(np.pi)*limit))**(1/3)

if __name__ == "__main__":
    print("no waves. Copper within 6 fm: at least %.3f W/kg, 10^%.1f over 1e-11 and 10^%.1f over 1e-10" %
          (heat_within(6*fm), np.log10(heat_within(6*fm)/1e-11), np.log10(heat_within(6*fm)/1e-10)))
    for n, p in CU_PROTONS.items(): h, tail, rms = fermi(*p); print("  %-13s Fermi fit: %.3f W/kg, %.1f%% of it beyond 6 fm, rms %.2f fm; bound with the tail left out %.3f" % (n, h, 100*tail, rms/fm, heat_within(6*fm, 1 - tail)))
    for x in (3.9, 4.2): print("  rms mass radius %.1f fm, any layout: at least %.3f W/kg" % (x, heat_rms(x*fm)))
    x = (15*hbar*G/(7*(7/3)**1.5*heat_within(6*fm)))**(1/3)/fm
    print("  0.049 W/kg holds for any layout with rms mass radius under %.2f fm; neutrons at %.2f fm if protons sit at 3.90" % (x, np.sqrt((63*x*x - 29*3.9**2)/34)))
    print("  carbon-12: at least %.1e/s, limit %.1e/s, 10^%.1f too much" % (carbon_floor(), BOREXINO, np.log10(carbon_floor()/BOREXINO)))
    print("layout constant %.3f" % layout_const())
    print("shared N(k): log10 of excess over the limit")
    for a in (1e-10, 3e-10, 1e-9, 1e-7, 1e-6, 1e-5, 1e-4):
        print("  a = %.0e m   shared %.1f   wave part only, matter at 370 km/s %.1f" %
              (a, np.log10(q_shared(a)/QMAX), np.log10(q_moving(a)/QMAX)))
    print("  shared N(k) passes above a = %.1e m; wave part only above %.1e m" %
          (1e-6*(q_shared(1e-6)/QMAX)**.125, 1e-6*(q_moving(1e-6)/QMAX)**.125))
    for name, ((g, w0), lo, hi, r) in SYSTEMS.items():
        print("%-30s limit %.1e/s  log10 excess: dip 0.5 %.1f, dip 1e-6 %.1f, any N %.1f (running 1 s: %.1f)  1/k %.1e to %.1e m" %
              (name, r, *excess(g, lo, hi, r), c/hi, c/lo))
        C = loss_ceiling(g, lo, hi, r)
        print("      ceiling used %.1e/s; extra downward rate that hides it: any N %.0e/s, level N %.0e/s" % (C, least_friction(g, lo, hi, C), least_friction(g, lo, hi, C, False)))
        m, A = least_rate(g, lo, hi, .1)
        print("      no wave energy used: at least %.1e/s (GR emission strength %.1e/s), over the limit by %.1e" % (m, A, m/r))
    print("no waves, any noise: Newton's pull must be blurred over R0 > %.1e m" % dp_floor())
    x, q = h2_line(); print("H2 line, N level over an e-fold: 1/k = %.1e m, excess 10^%.1f" % (x, np.log10(q/QMAX)))
    print("  so blur above %.1f micrometres (%.1f if only the noise that blurred matter feels counts)" % (1e6*least_blur(), 1e6*least_blur(True)))
