"""Distance-only Gaussian BAO fit and independent v10 Eq. 19 check. Run from any directory."""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.linalg import solve_triangular
from scipy.optimize import minimize_scalar, brentq

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data" / "bao"
rows = np.array([line.split() for line in (DATA / "mean.txt").read_text().splitlines()
                 if line.strip() and not line.lstrip().startswith("#")])
z = rows[:, 0].astype(float)
data = rows[:, 1].astype(float)
cov = np.loadtxt(DATA / "cov.txt")
chol = np.linalg.cholesky(cov)
baryons = 0.05

def shape(distance, hubble):
    items = {"DV_over_rs": np.cbrt(z*distance**2/hubble),
             "DM_over_rs": distance, "DH_over_rs": 1/hubble}
    return np.array([items[k][i] for i, k in enumerate(rows[:, 2])])

def fit_scale(template):
    t = solve_triangular(chol, template, lower=True)
    d = solve_triangular(chol, data, lower=True)
    scale = (d @ t)/(t @ t)
    return float(scale), float(np.sum((d-scale*t)**2))

def standard(om):
    def h(redshift):
        return np.sqrt(om*(1+redshift)**3+1-om)
    distance = np.array([quad(lambda q: 1/h(q), 0, x, epsabs=1e-12)[0] for x in z])
    return shape(distance, h(z))

def reconstructed(om, initial_radius):
    # Units M=H0=b=1. Growing branch of Eq. 19 in v10, starting at a=1/4.
    def densities(N, chi):
        cref = 3*(om-baryons)*np.exp(-3*N)
        phase = cref/chi
        speed2 = cref*(1-1/chi)
        potential = 3*(1-om)+0.5*speed2
        total = 3*baryons*np.exp(-3*N)+phase+0.5*speed2+potential
        return np.sqrt(total/3), np.sqrt(speed2)

    def rhs(N, y):
        h, speed = densities(N, y[0])
        return (speed/h, np.exp(-N)/h)

    sol = solve_ivp(rhs, (np.log(.25), 0.), (initial_radius, 0.), method="DOP853",
                    rtol=2e-12, atol=1e-14, dense_output=True)
    if not sol.success:
        raise RuntimeError(sol.message)
    N = -np.log1p(z)
    radius, conformal = sol.sol(N)
    radius0, conformal0 = sol.sol(0.)
    h, _ = densities(N, radius)
    template = shape(conformal0-conformal, h)
    _, chi2_ref = fit_scale(standard(om))
    scale, chi2 = fit_scale(template)
    result = dict(initial_radius=initial_radius, phase_over_reference_today=float(1/radius0),
                  mass_today_over_mass_at_highest_z=float(radius[z.argmax()]/radius0),
                  chi2=chi2, scale=scale, delta_chi2=chi2-chi2_ref,
                  max_fractional_distance_observable_error=float(np.max(np.abs(template/standard(om)-1))))
    if result["max_fractional_distance_observable_error"] > 2e-9:
        raise ValueError("reconstructed histories disagree with distance integrals")
    return result

def main():
    chi2 = lambda om: fit_scale(standard(om))[1]
    om = minimize_scalar(chi2, method="bounded", bounds=(.05, .8), options={"xatol":1e-12}).x
    scale, best = fit_scale(standard(om))
    interval = [brentq(lambda x:chi2(x)-best-1, bound, om) for bound in (.05,.8)]
    result = dict(n_data=len(data), redshifts=np.unique(z).tolist(), omega_m=om,
                  delta_chi2_one_interval=interval, scale=scale, rd_h_Mpc=299792.458/(100*scale),
                  chi2=best, nominal_dof=len(data)-2,
                  designer_at_best_fit=[reconstructed(om, x) for x in (1.2,1.8)],
                  designer_as_in_v10=[reconstructed(.30,x) for x in (1.2,1.8)])
    dest = ROOT/"results"
    dest.mkdir(exist_ok=True)
    (dest/"designer_bao.json").write_text(json.dumps(result,indent=2)+"\n")
    np.savetxt(dest/"bao_predictions.csv",
               np.column_stack([z, rows[:,2], data, np.sqrt(cov.diagonal()),scale*standard(om)]),
               fmt="%s", delimiter=",", header="z,quantity,measurement,marginal_sigma,best_fit", comments="")
    print(json.dumps(result,indent=2))

if __name__ == "__main__":
    main()
