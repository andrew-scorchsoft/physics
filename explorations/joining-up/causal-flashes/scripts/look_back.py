"""How well can a flash tell matter from empty space, if it may only look at species 2 inside the past cone of one event?
Free scalar, 3+1 dimensions, spherical waves. C = phi_2(g), g a small bump just after the event.
Find a real e with support in the past cone, looking back a time T, that makes ||(phi_2(g) + i phi_2(e))|0>|| small.
Method 1: e lives on the slice t = -T, r < T (field and momentum there fix everything inside the double cone).
Method 2: e is a sum of space-time bumps spread through the past cone.  Same Hilbert space, different trial functions."""
import numpy as np
def bump(u): 
    o = np.zeros_like(u); k = abs(u) < 1; o[k] = np.exp(1 - 1/(1 - u[k]**2)); return o
k = (np.arange(2400) + .5)*.0125            # momenta up to 30
def j0(kr): return np.sinc(kr/np.pi)
def radial(a, r, dr): return 4*np.pi*(j0(np.outer(k, r))@(a*r*r))*dr
def setup(m):
    E = np.sqrt(k*k + m*m); w = np.sqrt(k*k/(2*E)*.0125/(2*np.pi**2))      # one-particle norm
    s = (np.arange(400) + .5)/400
    ghat = radial(bump(s*1.), s, 1/400)     # radial profile, radius 1
    t = (np.arange(400) + .5)/200 - 1; ft = np.exp(1j*np.outer(E, t + 2))@bump(t)/200   # time profile, 1 < t < 3
    return E, w, w*ghat*ft
def solve(cols, target, cut=1e-10):
    A = np.concatenate([(1j*cols).real, (1j*cols).imag]); b = -np.concatenate([target.real, target.imag])
    A = A/np.linalg.norm(A, axis=0); x, *_ = np.linalg.lstsq(A, b, rcond=cut); return np.linalg.norm(A@x - b)/np.linalg.norm(b)
def slice_method(m, T, width=.5):
    E, w, tg = setup(m); c = np.arange(0, T - width + 1e-9, width/2.5); cols = []
    r = (np.arange(int(T*60)) + .5)/60
    for c0 in c:
        a = bump((r - c0)/width) + bump((r + c0)/width); f = w*radial(a, r, 1/60)*np.exp(-1j*E*T); cols += [f, 1j*E*f]
    return solve(np.array(cols).T, tg)
def bulk_method(m, T, width=.6):
    E, w, tg = setup(m); cols = []; r = (np.arange(int(T*40)) + .5)/40
    tt = (np.arange(60) + .5)/30 - 1; ft = np.exp(1j*np.outer(E, tt*width))@bump(tt)/30*width
    for t0 in np.arange(-T + width, -2*width + 1e-9, .6):
        for c0 in np.arange(0, -t0 - 2*width + 1e-9, .3):       # bump stays inside r < |t|
            cols.append(w*radial(bump((r - c0)/width) + bump((r + c0)/width), r, 1/40)*ft*np.exp(1j*E*t0))
    return solve(np.array(cols).T, tg), len(cols)
if __name__ == "__main__":
    print("Best ||(phi(g) + i phi(e))0|| / ||phi(g)0||.  1 means blind; 0 means the flash never fires in empty space")
    print("mass     " + "".join(f"  T={T:<6}" for T in (2, 4, 8, 12, 16, 24)))
    for m in (0., .5, 1., 2., 4.): print(f"m = {m:<4} " + "".join(f" {slice_method(m, T):8.2e}" for T in (2, 4, 8, 12, 16, 24)), flush=True)
    print("Second method, bumps in space-time (fewer trial functions, so a weaker bound from above)")
    for m in (0., 1., 2., 4.): print(f"m = {m:<4} " + "".join(f"  T={T}: {bulk_method(m, T)[0]:.2e}" for T in (3, 6, 9, 12)), flush=True)
