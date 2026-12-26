"""Two-fluid E_G tests from CMB lensing × BOSS and DESI lensing × spectroscopy.

Requires Python 3, numpy, scipy and the neighbouring weyl_growth.py,
wenzl_cmass.csv, wenzl_lowz.csv and Fig7.dat. Does not need the DES Weyl chains.
"""
from pathlib import Path
import json
import hashlib
import numpy as np
from scipy.integrate import cumulative_trapezoid, solve_ivp
from weyl_growth import A_INIT, MODEL_NAMES, OMEGA_B, OMEGA_C, OMEGA_M, hubble
from weyl_growth import lcdm_growth_rate, solve

HERE = Path(__file__).resolve().parent
Z_ACT = {"cmass": .555, "lowz": .316}


def theory(model, z, phase_seed=1., rate_seed=1.):
    """Return the metric source rescaled to the E_G convention and both velocities."""
    sol = solve(model, phase_seed, rate_seed)[1]
    x, db, vb, dc, vc = sol.sol(-np.log1p(z))
    return OMEGA_B*db + OMEGA_C*dc/x, vb, vc


def eg(triplet, q):
    numerator, vb, vc = triplet
    return numerator / ((1-q)*vb + q*vc)


def q_crossing(triplet, eg_limit):
    numerator, vb, vc = triplet
    return (numerator/eg_limit-vb)/(vc-vb)


def measured_intervals(sample):
    data = np.genfromtxt(HERE / f"wenzl_{sample}.csv", names=True, delimiter=",",
                         dtype=None, encoding="utf8")
    result = {}
    for name in ("ACT", "Planck", "Combined"):
        d = data[data["curve"] == name]
        z = np.linspace(d["eg"].min(), d["eg"].max(), 30001)
        p = np.interp(z, d["eg"], d["density"])
        cdf = cumulative_trapezoid(p, z, initial=0)
        cdf /= cdf[-1]
        quantiles = np.interp([.025,.15865,.5,.84135,.975], cdf, z)
        result[name] = quantiles.tolist()
    return result


def fluid_checks():
    """Independently integrate the bulk tracer acceleration, with conserved constituents."""
    result = {}
    for name in MODEL_NAMES[1:]:
        sol = solve(name)[1]
        q0 = .8
        x_today = sol.sol(0)[0]

        def q(x):
            m_rel = x_today / x
            return q0*m_rel/(1-q0+q0*m_rel)

        def derivative(n, velocity):
            a = np.exp(n)
            x, db, vb, dc, vc = sol.sol(n)
            mult = 1 / (a**3 * hubble(a)**2)
            ob, oc = OMEGA_B*mult, OMEGA_C*mult/x
            h = -1.5 * OMEGA_M*mult
            drift = -np.sqrt(3*OMEGA_C*mult*(1-1/x))/x
            source = 1.5*(ob*db + oc*dc)
            return -(2+h+q(x)*drift)*velocity + source + 3*q(x)*oc*dc/x**2

        t = np.linspace(np.log(A_INIT), 0, 200)
        r = solve_ivp(derivative, (t[0],t[-1]), [lcdm_growth_rate(A_INIT)],
                      t_eval=t, rtol=1e-10, atol=1e-12, method="DOP853")
        x, _, vb, _, vc = sol.sol(t)
        error = max(abs(r.y[0]/((1-q(x))*vb+q(x)*vc)-1))
        assert error < 1e-8
        result[name] = error
    return result


def main():
    out = {"act": {}, "desi": {}, "mixture_identity_max_error": fluid_checks()}
    for sample,z in Z_ACT.items():
        obs = measured_intervals(sample)
        low95 = obs["Combined"][0]
        rows = {}
        for name in MODEL_NAMES:
            v = theory(name,z)
            predictions = {str(q): eg(v,q) for q in (0.,.5,.8,1.)}
            row = {"EG_local_q": predictions}
            if name == "LCDM":
                assert abs(predictions["0.0"] - OMEGA_M/lcdm_growth_rate(1/(1+z)))<1e-8
            else:
                threshold = q_crossing(v,low95)
                variation = [theory(name,z,ds,vs) for ds in (.8,1.,1.2) for vs in (.7,1.,1.3)]
                row["q_at_low95"] = threshold
                row["q_at_low95_seed_range"] = [min(q_crossing(p,low95) for p in variation),
                                                max(q_crossing(p,low95) for p in variation)]
                row["phase_limit_seed_range"] = [min(eg(p,1.) for p in variation),
                                                 max(eg(p,1.) for p in variation)]
                row["half_mix_seed_range"] = [min(eg(p,.5) for p in variation),
                                              max(eg(p,.5) for p in variation)]
            rows[name]=row
        out["act"][sample]={"z":z,"quantiles":obs,"models":rows}
    desi_file=HERE/"Fig7.dat"
    assert hashlib.sha256(desi_file.read_bytes()).hexdigest()=="3aafe6b1271c02d1373ac47a523e065674f57f478cbdf2138fff2c30a44481c4"
    data=np.loadtxt(desi_file)
    # No tomographic covariance in the Zenodo release; never apply diagonal chi-square.
    for idx,label in ((1,"KiDS"),(3,"HSC")):
        _,_,z,m,sigma,*rest=data[(data[:,0]==1)&(data[:,1]==idx)].T
        row={}
        for name in MODEL_NAMES:
            v=theory(name,z)
            row[name]={}
            for q in (0.,.5,.8,1.):
                p=eg(v,q)
                pulls=(m-p)/sigma
                row[name][str(q)]={"E_G":p.tolist(),"marginal_residuals_sigma":pulls.tolist(),
                                  "mean_standardised_residual":float(np.mean(pulls))}
        out["desi"][label]={"z":z.tolist(),"mean":m.tolist(),"error":sigma.tolist(),"models":row}
    print(json.dumps(out,indent=2))


if __name__=="__main__":
    main()
