"""Heat from the loss term, against what cold solids show. The first half of the draft paper.

The theorem and its proof are in paper/note.tex. Their wording is the heating referee's
(heating/REFEREE.md, part 3). In short: the loss -K a sum_x [m(x),[m(x),rho]], with a = alpha - beta,
adds energy at hbar^2 K a sum_j <int |grad_j m|^2>/M_j. If each group's mass stays within `size` of a
centre, that's at least hbar^2 K a (45/4 pi)/size^5 watts per kilogram. The sum over particles isn't
ours: it's in Piccione, 2511.00644, Section II and Table I.

Three numbers here differ slightly from the reports in heating/, which round 1/alpha to 2.4e-67.
With LIGO's own 7.5e-10 the cap is 2.44e-67 and the heat at 3 angstroms is 584 W/kg, not 594."""
import os
import numpy as np
import interference as si, bound as bd

BALL = 45/(4*np.pi)                          # least int |grad m|^2 for unit mass within unit distance
COLD, CUORE = 1e-10, 3e-6/742                # W/kg. 1801.06857 and 2109.14980; 1904.05745
LUMP = 385/3600.                             # W/kg that warms copper by 1 K an hour at room temperature
D_LPF = 1.0e-55                              # Pathfinder's cap on the scalar noise, 2605.05375


def diff_ligo(om25=7.5e-10): return (2/3)/bd.ceiling(om25)
def diff_pathfinder(): return (25/9)/D_LPF


def floor_25_9():
    """Least (alpha-beta) x D_scalar, with D_scalar = (3 alpha - 8 beta)/(alpha (alpha - 3 beta)), beta < alpha/3."""
    b = np.linspace(-20, 1/3 - 1e-6, 2000001); f = (1 - b)*(3 - 8*b)/(1 - 3*b); i = f.argmin(); return f[i], b[i]


def heat(diff, size): return si.hbar**2*si.K*diff*BALL/size**5           # W/kg, whatever the material
def gap(diff, size, seen=COLD): return heat(diff, size)/seen
def smear(diff, seen=COLD): return (heat(diff, 1e-10)/seen)**.2*1e-10    # size at which the clash ends
def power(diff, size, start): return np.log(gap(diff, size))/np.log(start/size)


def least_constant(tries=400, seed=4):
    """int |grad m|^2 over M^2 for random lumps inside the unit ball, and for a^2 - r^2."""
    r = np.linspace(0, 1, 4001); I = lambda y: np.trapezoid(4*np.pi*r*r*y, r); g = np.random.default_rng(seed)
    val = lambda m: I(np.gradient(m, r)**2)/I(m)**2
    return min(val((1 - r*r)*(1 + g.normal(0, .6, 5) @ np.array([np.cos(k*np.pi*r) for k in range(1, 6)]))) for _ in range(tries)), val(1 - r*r)


def direct(seed=0, n=48, L=10., M=(1., 2.5), q=(.7, -.4)):
    """Two interacting, overlapping particles in a magnetic-type potential A, in a random smooth state.
    Energy gain straight from the double commutator with H, against the sum over particles."""
    g = np.random.default_rng(seed); dx = L/n; x = np.arange(n)*dx; k = 2*np.pi*np.fft.fftfreq(n, dx)
    X = np.meshgrid(x, x, indexing="ij"); w = 2*np.pi/L
    psi = np.zeros((n, n), complex); psi[:4, :4] = g.normal(size=(4, 4)) + 1j*g.normal(size=(4, 4))
    psi = np.fft.ifft2(np.roll(psi, (-2, -2), (0, 1))); psi /= np.sqrt((abs(psi)**2).sum())
    A = .5*np.sin(w*x); V = 3*np.cos(w*(X[0] - X[1])) + np.cos(w*X[0])
    def mom(f, j):
        s = [1, 1]; s[j] = n; return np.fft.ifft(np.fft.fft(f, axis=j)*k.reshape(s), axis=j) - q[j]*A[X[j].round(9).__truediv__(dx).round().astype(int)]*f
    H = lambda f: sum(mom(mom(f, j), j)/(2*M[j]) for j in (0, 1)) + V*f
    ks = np.arange(1, 5)*w; am = [np.exp(-(ks*s)**2/2)*2/L for s in (1.1, .8)]
    shape = lambda c, y: 1/L + (am[c][:, None, None]*np.cos(ks[:, None, None]*y)).sum(0)
    slope = lambda c, y: -(am[c][:, None, None]*ks[:, None, None]*np.sin(ks[:, None, None]*y)).sum(0)
    got = want = 0.
    for y in x:
        m = M[0]*shape(0, y - X[0]) + M[1]*shape(1, y - X[1])
        got += 2*np.vdot(m*psi, H(m*psi)).real - 2*np.vdot(m*m*psi, H(psi)).real
        want += sum((abs(psi)**2*M[j]*slope(j, y - X[j])**2).sum() for j in (0, 1))
    return got*dx, want*dx


def smooth_total(spacing=.5, width=1.):
    """FALSE idea, planted: 'a smooth solid can't heat'. A row of overlapping lumps: slope of the total,
    and the sum of each lump's own slope, per lump."""
    y = np.linspace(0, spacing, 200, endpoint=False); c = np.arange(-60, 61)*spacing
    s = -(y[:, None] - c)/width**2*np.exp(-(y[:, None] - c)**2/2/width**2)
    return (s.sum(1)**2).mean(), (s**2).sum(1).mean()


def lin_einstein(h, p):
    """Linearised Einstein tensor of h (lower indices), up to one overall factor, for a wave exp(ipx)."""
    e = np.diag([-1., 1, 1, 1]); p2 = p @ e @ p; ph = (e @ p) @ h; tr = np.trace(e @ h)
    Ric = .5*(p2*h - np.outer(p, ph) - np.outer(ph, p) + np.outer(p, p)*tr)
    return Ric - .5*e*np.trace(e @ Ric)


def own_pull(tries=200, seed=6):
    """Referee 5's shift argument, coded separately. The field's weight is a quadratic form in G[h] - T.
    If p.T = 0, h0 = (2/p^2)(T - eta tr T/2) solves G[h0] = T, so the average history drops out of the
    weight, whatever alpha and beta are, and h0.dT (Einstein's pull) is all that's left.
    Returns the worst error of G[h0] = T, of h0.dT under a change of gauge, and the least mismatch that
    any h can reach for matter at rest that isn't conserved (planted: it must not be zero)."""
    g = np.random.default_rng(seed); e = np.diag([-1., 1, 1, 1]); a = b = 0.; c = 9.
    pairs = [(m, n) for m in range(4) for n in range(m, 4)]
    for _ in range(tries):
        p = g.normal(size=4); p2 = p @ e @ p
        if abs(p2) < .05: continue
        P = np.eye(4) - np.outer(p, e @ p)/p2
        T, dT = (P @ (s + s.T) @ P.T for s in g.normal(size=(2, 4, 4)))
        h = 2/p2*(T - .5*e*np.trace(e @ T)); x = g.normal(size=4)
        a = max(a, abs(lin_einstein(h, p) - T).max()/abs(T).max())
        up = e @ dT @ e; b = max(b, abs(np.sum(up*(np.outer(p, x) + np.outer(x, p)))))
        A = []
        for m, n in pairs:
            u = np.zeros((4, 4)); u[m, n] = u[n, m] = 1; A.append(lin_einstein(u, p).ravel())
        rest = np.zeros(16); rest[0] = 1; A = np.array(A).T
        c = min(c, np.linalg.norm(A @ np.linalg.lstsq(A, rest, rcond=None)[0] - rest))
    return a, b, c


def radiation(f=1e13, rho=8960.):
    """Slowing (per s) of copper atoms by gravitational waves at frequency f: one atom, and at most, if every
    atom within a reduced wavelength moved in step. An order of magnitude, after referee5_drain.py."""
    m = 63.546*si.u; w = 2*np.pi*f; one = 10/3*si.GN*m*w**2/si.C**3
    return one, one*rho/m*(si.C/w)**3


def since(z, Om=.31):
    """Share of the waves in the background made since redshift z, with the real expansion history."""
    a = np.linspace(1e-4, 1, 200001); y = 1/np.sqrt(Om/a**3 + 1 - Om); I = lambda k: np.trapezoid(y[k], a[k])
    return I(a >= 1/(1 + z))/I(a > 0)


def drag():
    """SUPERSEDED for the drain by own_pull() and radiation(). Drag that would carry the heat away (per s), for copper at 0.01 K and 300 K with 3-angstrom atoms,
    and gravity's own drag G M w^2/c^3 at w = 1e14 per s, raised by a day's build-up (there is none)."""
    m = 63.546*si.u; P = heat(diff_ligo(), 3e-10)*m; w = 1e14
    return P/(3*si.kB*.01), P/(3*si.kB*300), si.GN*m*w**2/si.C**3*w*86400


def least_noise(tries=300, seed=6):
    """Theorem 3's trade-off. Average over the field phi of exp(-(phi - chi (p+m)/2)^2/2S - Sf (p-m)^2/2), hbar = 1:
    its smallest eigenvalue just above and just below S Sf = chi^2/4, and the least (S + Sf)/|chi| over random S, chi."""
    g = np.linspace(-3, 3, 41); p, m = np.meshgrid(g, g, indexing="ij"); r = np.random.default_rng(seed); lo = []
    low = lambda S, chi, Sf: np.linalg.eigvalsh(np.exp(-(.4 - chi*(p + m)/2)**2/(2*S) - Sf*(p - m)**2/2)).min()
    for S, chi in zip(10**r.uniform(-.3, .5, 6), r.uniform(.5, 1.5, 6)):
        f = chi**2/(4*S); lo.append((low(S, chi, 1.02*f), low(S, chi, .8*f)))
    S, chi = 10**r.uniform(-3, 3, tries), 10**r.uniform(-3, 3, tries)
    return min(x[0] for x in lo), max(x[1] for x in lo), ((S + chi**2/(4*S))/chi).min()


def thermal(seed=7, n=30, tries=200):
    """Random level systems in a thermal state: least ratio of heat with extra noise at some frequencies (symmetric in
    frequency) to heat with level noise, and how far the level-noise heat is from half the double commutator."""
    r = np.random.default_rng(seed); worst, off = 9., 0.
    for _ in range(tries):
        E = np.sort(r.uniform(0, 5, n)); A = r.normal(size=(n, n)) + 1j*r.normal(size=(n, n)); T = 10**r.uniform(-1.5, 1.5)
        p = np.exp(-(E - E[0])/T); p /= p.sum(); d = E[:, None] - E[None, :]; H = np.diag(E); A = A + A.conj().T
        flat = (abs(A)**2*d*p).sum(); c = A@H - H@A
        off = max(off, abs(flat - .5*np.trace((c@A - A@c)@np.diag(p)).real)/flat)
        N = 1 + 10**r.uniform(-1, 3)*np.exp(-(abs(d) - r.uniform(0, 5))**2/r.uniform(.1, 2)**2); worst = min(worst, (abs(A)**2*d*N*p).sum()/flat)
    return worst, off


def floor_heat(size): return 1.5*si.hbar*si.GN/size**3                   # W/kg, Theorem 3: whatever the noise strength does
def floor_ball(size):
    """The same from wavelengths: 2 pi hbar G times the sum over k of |shape|^2 for an even ball."""
    x = np.linspace(1e-6, 2000, 2000001); f = 3*(np.sin(x) - x*np.cos(x))/x**3
    return 2*np.pi*si.hbar*si.GN*np.trapezoid(x*x*f*f, x)/(2*np.pi**2)/size**3
def floor_real(rms=3.9022, edge=.55):
    """The same for a copper nucleus with a soft edge (Fermi shape, fm) and the measured charge radius; and the share of it beyond 6 fm."""
    r = np.linspace(0, 30, 30001); I = lambda y: np.trapezoid(y, r); shape = lambda R: 1/(1 + np.exp((r - R)/edge)); a, b = 3., 5.
    for _ in range(50):
        R = (a + b)/2; f = shape(R); a, b = (R, b) if I(r**4*f)/I(r**2*f) < rms**2 else (a, R)
    return 2*np.pi*si.hbar*si.GN*I(4*np.pi*r**2*f**2)/I(4*np.pi*r**2*f)**2*1e45, I(np.where(r > 6, r**2*f, 0))/I(r**2*f)
def floor_width(seen=COLD): return (si.hbar*si.GN/(4*np.pi**.5*seen))**(1/3)   # Gaussian width; 2109.14980's own formula


def carbon(size=4e-15):
    """Carbon-12 lifted to 4.44 MeV. Least rate for any shape inside `size`; for a surface-peaked shape; what Borexino
    allows; friction (jumps down per s) that would hide the two rates."""
    q = (2*si.u)**2*39.7e-60; k = si.GN/si.hbar*4*np.pi/5*q               # B(E2) 0.00397 e2b2, 1312.5975; mass = 2u per proton
    r = np.linspace(1e-3, 14, 40001); y = np.exp((r - 2.1)/.45); t = r*y/(1 + y)**2; dr = r[1] - r[0]
    t /= np.trapezoid(t*r**4, r); inner = np.cumsum(t*r**4)*dr
    real = k*2*np.trapezoid(t*inner/r, r)*1e75; least = k/size**5
    seen = 1329/(488*86400*1e8/120.19*9*6.02214e23)                      # 0808.2868: 1,329 events, 488 days, 100 t of C9H12
    return least, real, seen, (least/2)**2/seen, (real/2)**2/seen


def figure():
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "sans-serif", "mathtext.fontset": "dejavusans"})
    ink, teal, rust = "#173348", "#006B6B", "#A33F19"
    a = np.logspace(-15.3, -5.5, 300); L, P = diff_ligo(), diff_pathfinder()
    fig, ax = plt.subplots(figsize=(6.7, 3.75), dpi=170)
    ax.loglog(a, heat(L, a), color=rust, lw=2.2); ax.loglog(a, heat(P, a), color=teal, lw=2.2, ls=(0, (5, 2)))
    ax.axhspan(1e-14, COLD, color=ink, alpha=.10, lw=0); ax.axhline(COLD, color=ink, lw=1.2)
    ax.axhline(LUMP, color=ink, lw=.8, ls=":")
    ax.axvspan(1e-10, 3e-10, color=ink, alpha=.10, lw=0)
    ax.plot([3e-10]*2, [heat(L, 3e-10), heat(P, 3e-10)], "o", color=ink, ms=5, zorder=5)
    ax.annotate("580 W/kg", (3e-10, heat(L, 3e-10)), (7e-10, 3e4), fontsize=9.5, color=ink, arrowprops=dict(arrowstyle="-", color=ink, lw=.7))
    t = dict(fontsize=9.5, color=ink)
    ax.text(1.2e-12, 1e17, "At LIGO's cap", color=rust, fontsize=9.5); ax.text(6.5e-16, 3e3, "At LISA Pathfinder's cap", color=teal, fontsize=9.5)
    ax.text(6.5e-16, 2.3e-13, "What cold copper shows: under $10^{-10}$ W/kg", **t)
    ax.text(3e-6, 5e-1, "Copper warming 1 K an hour", ha="right", **t)
    ax.text(8e-15, 3e27, "A nucleus: 5 fm", **t); ax.axvspan(4.6e-15, 5.4e-15, color=ink, alpha=.10, lw=0)
    ax.text(1.73e-10, 3e27, "An atom: 1 to 3 \u00c5", ha="center", **t)
    ax.set_xlim(5e-16, 3e-6); ax.set_ylim(1e-14, 1e30)
    ax.set_xlabel("Distance a within which each atom\'s mass is taken to lie (m)", **t); ax.set_ylabel("Least heat (W/kg)", **t)
    ax.tick_params(labelsize=9, colors=ink); [ax.spines[k].set_visible(False) for k in ("top", "right")]
    fig.tight_layout(); H = bd.HERE
    fig.savefig(os.path.join(H, "../paper/heat.pdf"), metadata={"CreationDate": None}); fig.savefig(os.path.join(H, "../heat.png")); plt.close(fig)


if __name__ == "__main__":
    L, P = diff_ligo(), diff_pathfinder()
    print("floor of (alpha-beta) D_scalar and beta/alpha there:", floor_25_9(), " 25/9 =", 25/9)
    for s in (5e-15, 1e-10, 3e-10, si.R):
        print("within %.2g m: LIGO %.3g W/kg (gap %.3g, CUORE %.2g, lump %.2g), log-uniform %.3g; Pathfinder %.3g (gap %.3g)" % (
            s, heat(L, s), gap(L, s), gap(L, s, CUORE), gap(L, s, LUMP), heat(diff_ligo(2.6e-10), s), heat(P, s), gap(P, s)))
    print("smearing that ends the clash: LIGO %.3g m, Pathfinder %.3g m" % (smear(L), smear(P)))
    lam = si.C/25
    print("powers of length: LIGO 3 A %.2f, 1 A %.2f; Pathfinder's 46 mm to 1 A %.2f, 3 A %.2f" % (power(L, 3e-10, lam), power(L, 1e-10, lam), power(P, 1e-10, .046), power(P, 3e-10, .046)))
    print("least constant, random and best:", least_constant(), BALL)
    print("double commutator against the sum:", [direct(k) for k in range(3)])
    print("smooth total: slope of total, of parts:", smooth_total()); print("drag:", drag())
    print("field's pull on conserved matter, errors, and planted mismatch:", own_pull(), " radiation drag, one atom and at most:", radiation(), " made since z = 1:", since(1))
    figure()
