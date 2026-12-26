"""Version 12. Late-time effective fluid, DESI DR2 distances and conditional warp scores."""
from pathlib import Path
import csv
import hashlib
import importlib.util
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import minimize_scalar
from scipy.special import logsumexp

HERE = Path(__file__).resolve().parent
OBS = HERE.parent / "observations"
BAO = OBS / "deep-tests/bao/data"
WARP = OBS / "further-tests/local-gravity"
B, R = .049, .000092
NI = -np.log(4.)
LEVELS = (np.inf, 80., 40., 30., 20., 10.)
INPUTS = {
    BAO / "mean.txt": "9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585",
    BAO / "cov.txt": "252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509",
    WARP / "warp_refit.py": "ad6f939389ee9d9c39ccbdd32864203e57e361e98fe24795cb96995e98d1dd06",
    WARP / "warp_measurements.npz": "a8c5bfe8cd85f2eab19af3b29a86dd3cc5af3b12dcdd336458d580fcd893978f",
}

def write(name, rows):
    with (HERE / name).open("w", newline="") as fp:
        out = csv.DictWriter(fp, fieldnames=list(rows[0]), lineterminator="\n")
        out.writeheader()
        for row in rows:
            out.writerow({k: f"{v:.12g}" if isinstance(v, (np.floating, float)) else v
                          for k, v in row.items()})

def evolve(ell, c, ti=.6, rtol=2e-12):
    """Evolve t=tanh(chi/2L), u=d(chi/M)/dN and distance in 1/H_star."""
    d = 1 - B - R - c
    def components(n, state):
        t, u = state[:2]
        y = np.exp(-3*n)
        ratio = (1-t*t)/(1-ti*ti)
        b, rad, cold, pot = B*y, R*np.exp(-4*n), c*y*ratio, d*ratio
        h2 = (b+rad+cold+pot)/(1-u*u/6)
        g = -(1.5*(b+cold)+2*rad)/h2 - u*u/2
        return h2, g, cold, pot, ratio
    def rhs(n, state):
        t, u, _ = state
        h2, g, cold, pot, _ = components(n, state)
        return [(1-t*t)*u/(2*ell), -(3+g)*u+3*t/ell*(cold+pot)/h2,
                np.exp(-n)/np.sqrt(h2)]
    s = solve_ivp(rhs, (NI, 0), [ti, 0., 0.], method="DOP853",
                  rtol=rtol, atol=rtol*.01, dense_output=True)
    assert s.success
    def at(n):
        t, u, dist = s.sol(n)
        h2, g, cold, pot, ratio = components(n, (t,u))
        return dict(t=t, u=u, h=np.sqrt(h2), g=g, ratio=ratio, alpha=2*(t/ell)**2,
                    omega_c=cold/h2, omega_U=pot/h2, omega_K=u*u/6,
                    distance=s.y[2,-1]-dist, q=-1-g)
    return at

def load_bao():
    rows = np.loadtxt(BAO/"mean.txt", dtype=str, skiprows=1)
    z, obs = rows[:,:2].astype(float).T
    kind = rows[:,2]
    C = np.loadtxt(BAO/"cov.txt")
    assert len(obs)==13 and np.allclose(C, C.T) and set(kind)=={
        'DH_over_rs','DM_over_rs','DV_over_rs'}
    L = np.linalg.cholesky(C)
    def white(x):
        return np.linalg.solve(L,x)
    def score(at):
        h0 = at(0.)['h']
        vals = at(-np.log1p(z))
        dm = vals['distance']*h0
        dh = h0/vals['h']
        model = np.where(kind=='DH_over_rs',dh,np.where(kind=='DM_over_rs',dm,
                         (z*dm**2*dh)**(1/3)))
        w = white(model)
        scale = w@white(obs)/(w@w)
        pred = scale*model
        diff = white(pred-obs)
        return diff@diff, scale, pred
    return z, obs, kind, score

def refit(ell, score, ti=.6):
    def cost(c):
        return score(evolve(ell, c, ti))[0]
    grid = np.linspace(.14,.45,32)
    i = np.argmin([cost(c) for c in grid])
    assert 0<i<len(grid)-1
    fit = minimize_scalar(cost, bounds=(grid[i-1],grid[i+1]),method="bounded",
                          options={"xatol":1e-11})
    assert fit.success
    return fit.x, evolve(ell, fit.x, ti)

def local_test():
    file = WARP/"warp_refit.py"
    spec = importlib.util.spec_from_file_location("warp", file)
    wr = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(wr)
    with np.load(WARP/"warp_measurements.npz") as f:
        data = dict(f)
    n = -np.log1p(data['redshift'])
    assert len(n)==3968 and min(n)>=NI and max(n)<=0
    rules = {o: wr.rule(data,o) for o in (5,7,11)}
    def marginal(a, o):
        pts, coeff = rules[o]
        like = wr.loglike_at_signal(data,a)
        return logsumexp([like(p)+w for p,w in zip(pts,coeff)])
    null = {o:marginal(np.zeros(len(n)),o) for o in rules}
    def test(at):
        amp = at(n)['alpha']
        out = {}
        for k, factor in [('fid',1.), ('alt',data['reff'])]:
            for o in rules:
                out[f"{k}{o}"] = -2*(marginal(amp*factor,o)-null[o])
        return out
    return test

def main():
    for f, digest in INPUTS.items():
        assert hashlib.sha256(f.read_bytes()).hexdigest()==digest, f
    z, obs, kind, score = load_bao()
    static = local_test()
    stats, distances, histories = [], [], []
    for ti,ell in [(0.6,k) for k in LEVELS] + [(.3,20.),(.9,60.)]:
        c, at = refit(ell, score, ti)
        chi2, ruler, pred = score(at)
        now = at(0.)
        assert max(abs(score(evolve(ell,c,ti,rtol=2e-10))[2]-pred)) < 1e-7
        for zi in np.unique(z):
            cross = quad(lambda l: np.exp(-l)/at(l)['h'], -np.log1p(zi),0,
                         epsrel=1e-11,epsabs=1e-11)[0]
            assert abs(cross-at(-np.log1p(zi))["distance"])<1e-9
        n = np.linspace(NI,0.,161)
        t = at(n)
        if np.isinf(ell):
            h2 = (c+B)*np.exp(-3*n)+R*np.exp(-4*n)+1-c-B-R
            assert np.max(abs(t['h']**2-h2))<1e-12
        else:
            # The FLRW null test, evaluated with reconstructed fluid terms.
            y = np.exp(-3*n)
            rho = t['h']**2-B*y-R*np.exp(-4*n)
            pres = -(1+2*t['g']/3)*t['h']**2-R*np.exp(-4*n)/3
            d = 1-B-R-c
            rec = (rho-pres)/(2+c*y/d)
            assert np.max(abs(rec-d*t['ratio']))<2e-13
            assert np.max(abs(t['alpha']/2 - (1-rec*(1-ti**2)/d)/ell**2))<1e-13
            assert np.all(np.diff(t['ratio'])<0)
        stats.append(dict(ti=ti,ell=ell,c=c,ruler=ruler,chi2=chi2,
                          **{k:v for k,v in now.items() if k!='distance'}, **static(at)))
        for zi, key, val, p in zip(z,kind,obs,pred):
            distances.append(dict(ti=ti,ell=ell,z=zi,obs=key,value=val,prediction=p))
        for j,nj in enumerate(n):
            histories.append(dict(ti=ti,ell=ell,N=nj,**{k:v[j] for k,v in t.items()}))
        print(ti,ell,c,chi2,now['ratio'],stats[-1]['fid11'],flush=True)
    write("fits.csv",stats)
    write("distances.csv",distances)
    write("histories.csv",histories)
if __name__=="__main__":
    main()
