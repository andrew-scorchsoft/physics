"""1. Proposition 4's number by the PRIMAL route (find the best allowed law; the author used the dual).
   For each boost gam:  T >= (2/pi) int (1-sqrt(2f(w,w^2/gam^2)))_+ dw/w^2, subject to the sky.
2. [referee] The same if nothing slower than light is braked: then T(gam) = alpha/gam.  Least alpha, against Newton's law at 1 mm.
"""
import numpy as np, cvxpy as cp, sky
def solve(lw, lg, E0, smax=np.inf, scale="flat", sub=3):
    W = np.exp(lw); w = np.sqrt(W[1:]*W[:-1]); dw = np.diff(W); gm = np.exp((lg[1:]+lg[:-1])/2); nw, ng = len(w), len(gm)
    A = np.zeros((len(E0), nw, ng))
    for a in (np.arange(sub)+.5)/sub:                                                       # subcells, so that edges are smooth
        for b in (np.arange(sub)+.5)/sub:
            ww = W[:-1]*(W[1:]/W[:-1])**a; gg = np.exp(lg[:-1]+b*np.diff(lg)); s = (ww[:, None]/gg)**2
            A += sky.ratio_matrix(E0, ww[:, None], s, 2*s*np.diff(lg)*(ww*np.diff(lw))[:, None]*(s < smax))/sub**2
    A = A.reshape(len(E0), -1); used = A.max(0) > 1e-9                                      # cells the sky can't see: f = 1/2 is free
    c = (1/W[:-1]-1/W[1:])*2/np.pi; tail = 2/np.pi/W[0]*0                                   # below the grid: dropped (safe)
    u = c.max()*0+1/np.sqrt(W[0]*W[-1]); r = cp.Variable(used.sum(), nonneg=True)               # r = sqrt(2f) <= 1, f = r^2/2
    idx = -np.ones(nw*ng, int); idx[used] = np.arange(used.sum()); idx = idx.reshape(nw, ng); T = cp.Variable()
    con = [r <= 1]; B = A[:, used]/2
    con += [cp.sum_squares(cp.multiply(np.sqrt(B[i]), r)) <= 1 for i in range(len(E0)) if B[i].sum() > 1]
    for j in range(ng):
        m = idx[:, j] >= 0
        if m.any(): con.append(cp.sum(cp.multiply(c[m]/u, 1-r[idx[m, j]])) <= T*(1. if scale == "flat" else gm[0]/gm[j]))
    p = cp.Problem(cp.Minimize(T), con); p.solve(solver=cp.CLARABEL); return T.value*u*sky.HB*(1 if scale == "flat" else gm[0]), p.status
if __name__ == "__main__":
    print("1. PROPOSITION 4, |g| <= 1, best allowed law on two grids")
    for L, K, ref in ((40e-6, 6e5, 1.8e-22), (10e-6, 1.3e5, 8.7e-22), (1., 9.5e10, 1.2e-27)):
        kap = sky.HBC/L
        for nw, ng in ((70, 30), (110, 48)):
            t, st = solve(np.linspace(np.log(K*1e-2), np.log(K*1e3), nw+1), np.log(K/kap)+np.linspace(-3, 9, ng+1), np.geomspace(K*3e-3, K*30, 26), kap**2)
            print(f"   {L:.0e} m, grid {nw}x{ng}: T = {t:.2e} s ({st}); page: {ref:.1e}", flush=True)
    t, st = solve(np.linspace(np.log(6e3), np.log(6e8), 171), np.log(6e5/(sky.HBC/40e-6))+np.linspace(-3, 9, 76), np.geomspace(6e5*3e-3, 6e5*30, 26), (sky.HBC/40e-6)**2, sub=2)
    print(f"   4e-05 m, finer grid 170x75: T = {t:.2e} s ({st}); falling towards the page's lower bound", flush=True)
    print("2. NO DRAG BELOW LIGHT SPEED: T = alpha/gam.  Each window of gam alone gives a bound, alpha >= gam_low x (least T in the window).  |g| <= 1 at all timelike momenta, no length assumed")
    for g0 in (1e2, 1e4, 1e6, 1e8, 1e10, 1e12):
        for nw, ng in ((60, 12), (110, 24)):
            lg = np.linspace(np.log(g0), np.log(g0*30), ng+1)
            # where the sky bites: scan for K with a flat trial
            K = min(np.geomspace(1e2, 1e13, 45), key=lambda K: abs(np.log(sum(sky.ratio_matrix(np.array([K/2]), w, (w/(5*g0))**2, 2*(w/(5*g0))**2*3.4*w*.1).sum() for w in np.geomspace(K/2, 50*K, 47))+1e-300)))
            t, st = solve(np.linspace(np.log(K*1e-2), np.log(K*1e3), nw+1), lg, np.geomspace(max(K*3e-3, 1.), min(K*30, 1e11), 24), np.inf)
            print(f"   gam from {g0:.0e} to {30*g0:.0e}, grid {nw}x{ng}: photons near {K/2:.0e} eV, T >= {t:.1e} s, alpha >= {g0*t:.1e} s = {g0*t*sky.C:.1e} m ({st})", flush=True)
    print(f"   Newton at 1 mm (1/r^2 term below 4.5e-4) allows alpha <= {4.5e-7*np.pi/2:.1e} m")
