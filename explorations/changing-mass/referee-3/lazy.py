"""How wrong is a one-shot kernel with one fixed mass, with perfect averages (infinite density)? Error/signal over the last period, blurred."""
from modes import *
h = .05; m = 2**.5
def exact_const(mu, T):
    t, D, G = solve(lambda t: np.full_like(np.asarray(t, float), mu), T, 1, h=h); return G
class C(Switch): pass
from numpy import sqrt
def true(mf, T, nq=None):
    # RK4 part of solve only
    import modes
    q = None
    nq = nq or max(160, 5*T); x, wq = np.polynomial.legendre.leggauss(nq); q = (x+1)/2*7; wq = wq/2*7; t = np.arange(round((T+2)/h)+1)*h-1; dt = h/8; y = np.zeros((2, nq)); tr = np.zeros((nq, len(t)))
    F = lambda y, tt, mm: np.array([y[1], wt(np.array(tt))-(q*q+mm)*y[0]])
    for i in range(1, len(t)):
        for k in range(8):
            t0 = t[i-1]+k*dt; mm = [mf(t0+1e-9), mf(t0+dt/2), mf(t0+dt-1e-9)]
            a = F(y, t0, mm[0]); b = F(y+dt/2*a, t0+dt/2, mm[1]); c = F(y+dt/2*b, t0+dt/2, mm[1]); d = F(y+dt*c, t0+dt, mm[2]); y = y+dt/6*(a+2*b+2*c+d)
        tr[:, i] = y[0]
    n = round(1/h); return np.convolve((wq*q*q/(2*np.pi**2)*blobs()(q)**2)@tr, wt(np.arange(-n, n+1)*h)*h, 'valid')
if __name__ == '__main__':
    mw = ((1+sqrt(2))/2)**2
    for T in (8, 12, 16, 20, 28, 40):
        for name, mf in (('switch@T/2', lambda t: 1. if t < T/2 else 2.), ('drift', lambda t: 1+min(1, max(0, t/T)))):
            G = true(mf, T); r = []
            md = mw if name[0] == 's' else ((2/3)*(2**1.5-1))**2
            for mu in (1., 2., 1.5, md):
                g = true(lambda t: mu, T); r.append(amp(g-G, h, m, len(G)-1)/amp(G, h, m, len(G)-1))
            print(f"{name:11s} T={T:3d}: old mass {r[0]:.2f}, new mass {r[1]:.2f}, mean mu=1.5 {r[2]:.2f}, mean of sqrt(mu) over time {r[3]:.2f}", flush=True)
