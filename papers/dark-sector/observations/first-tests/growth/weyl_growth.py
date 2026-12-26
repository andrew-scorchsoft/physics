"""Compare the v10 prescribed late-time histories to four DES Y3 Weyl amplitudes.

Python 3, NumPy, SciPy. Run directly with neighbouring weyl_moments.json,
or use --chains PATH to verify/rebuild those compressed summaries.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp


HERE = Path(__file__).resolve().parent
Z = np.array([0.295, 0.467, 0.626, 0.771])
OMEGA_B = 0.05
OMEGA_C = 0.25
OMEGA_M = OMEGA_B + OMEGA_C
A_INIT = 0.25
CHAIN_RELEASE = "https://github.com/itutusaus/cosmosis_weyl/tree/2e438b2a575ae07c2ade1f4cb6e31a8db2520b24/chains"
RELEASE_HASHES = {
    "prior_opt": "df0dfefc518642437a824937859cc15350264e5096a7ab25c0cf472219c85794",
    "noprior_opt": "f17becda073dfffcecf3a02802d67c871b55a40a6003ca308cc2ccc5249f6b12",
    "noprior_pess": "8d5edcfcb08846a0937255ab1121e937e3d0bf27350e0918febafa63f28caaf0",
    "prior_pess": "5b9413cab279bf6bf4ff110ae0862071bdae983d8b7eacab69189d3830fb9022",
}
MODEL_NAMES = ("LCDM", "designer-1.2", "designer-1.8")


def moments(x, weights):
    weights = weights / weights.sum()
    mu = weights @ x
    residual = x - mu
    cov = (residual * weights[:, None]).T @ residual
    return {"mean": mu.tolist(), "cov": cov.tolist(),
            "effective_samples": float(1 / (weights @ weights))}


def ingest(chain_dir):
    output = {}
    for chain in ("noprior_pess", "prior_pess", "noprior_opt", "prior_opt"):
        p = chain_dir / f"des-y3-maglim-2x2pt-polychord_{chain}.txt"
        sha256 = hashlib.sha256(p.read_bytes()).hexdigest()
        if chain in RELEASE_HASHES:
            assert sha256 == RELEASE_HASHES[chain]
        with p.open() as f:
            header = f.readline().lstrip("#").strip().split()
        columns = ["cosmological_parameters--omega_m",
                   *(f"J_bin_bias--jhat{i}" for i in range(1, 5)), "weight"]
        data = np.loadtxt(p, usecols=[header.index(c) for c in columns])
        omega, x, weights = data[:, 0], data[:, 1:5], data[:, -1]
        assert (weights >= 0).all()
        base = moments(x, weights)
        # The extraction treats background Omega_m as free. Check how conditioning
        # near the specific Omega_m=0.30 expansion history moves the score.
        selected = weights * np.exp(-0.5 * ((omega - OMEGA_M) / 0.01) ** 2)
        base["omega30_window"] = moments(x, selected)
        base["sha256"] = sha256
        base["rows"] = int(len(x))
        output[chain] = base
    return output


def hubble(a):
    return np.sqrt(OMEGA_M / a**3 + 1 - OMEGA_M)


def lcdm_solution(a):
    """Growing solution of the flat, dust+Lambda growth ODE, H0=1 units."""
    integral = quad(lambda x: 1 / (x * hubble(x)) ** 3, 0, a,
                    epsabs=2e-13)[0]
    return hubble(a) * integral


def lcdm_growth_rate(a):
    h = hubble(a)
    growth = lcdm_solution(a)
    return -1.5 * OMEGA_M / (a**3 * h**2) + 1 / (a**2 * h**2 * growth)


def solve(model, phase_seed=1.0, rate_seed=1.0, tolerance=1e-11):
    lcdm = model == "LCDM"
    x0 = 1. if lcdm else float(model.split("-")[1])
    initial_rate = rate_seed * lcdm_growth_rate(A_INIT)
    y0 = [x0, 1., initial_rate, phase_seed, phase_seed * initial_rate]

    def derivative(N, y):
        x, db, vb, dc, vc = y
        a = np.exp(N)
        matter_factor = 1 / (a**3 * hubble(a)**2)
        ob = OMEGA_B * matter_factor
        oc_ref = OMEGA_C * matter_factor
        h = -1.5 * OMEGA_M * matter_factor
        if lcdm:
            oc, beta2, g = oc_ref, 0., 0.
        else:
            oc, beta2 = oc_ref / x, 1/x**2
            g = np.sqrt(3 * oc_ref * (1-1/x))
        drift = -g / x
        gravity = 1.5 * (ob*db + oc*dc)
        return [g, vb, -(2+h)*vb + gravity,
                vc, -(2+h+drift)*vc + gravity + 3*beta2*oc*dc]

    res = solve_ivp(derivative, (np.log(A_INIT), 0.), y0, method="DOP853",
                    rtol=tolerance, atol=tolerance/50, dense_output=True)
    if not res.success:
        raise RuntimeError(res.message)

    def predict(z):
        a = 1 / (1 + np.asarray(z))
        x, db, _, dc, _ = res.sol(np.log(a))
        return (OMEGA_B*db + OMEGA_C*dc/x) / (a**3 * hubble(a)**2)

    return predict, res


def profile(model_shape, moments_):
    data = np.asarray(moments_["mean"])
    covariance = np.asarray(moments_["cov"])
    weight_model = np.linalg.solve(covariance, model_shape)
    A = (weight_model @ data) / (weight_model @ model_shape)
    residual = data - A * model_shape
    return {"amplitude": float(A), "chi2": float(residual @ np.linalg.solve(covariance, residual)),
            "prediction": (A*model_shape).tolist()}


def scale_checks(model):
    if model == "LCDM":
        return {}
    _, solution = solve(model)
    N = np.linspace(np.log(A_INIT), 0, 501)
    a = np.exp(N)
    x = solution.sol(N)[0]
    multiplier = 1/(a**3*hubble(a)**2)
    oc = OMEGA_C * multiplier / x
    h = -1.5 * OMEGA_M * multiplier
    g = np.sqrt(3 * OMEGA_C * multiplier * (1-1/x))
    p = 3 * oc/x
    acceleration = (p-3*g)/2
    g_prime = acceleration - h*g
    p_prime = p * (-3-2*h-2*g/x)
    curvature = (2*h*acceleration + (p_prime-3*g_prime)/2)/g + 6*oc/x**2
    # A sample linear band, not a band-limit of the DES angular cuts.
    kmin, kmax = 0.02, 0.20     # h/Mpc
    ratio_min = 2997.92458*kmin/(a*hubble(a))
    ratio_max = 2997.92458*kmax/(a*hubble(a))
    h0ev = 1.49e-33           # H0=70 km/s/Mpc
    mass_over_h = (1e-20/h0ev) * x[-1] / x / hubble(a)
    return {"max_abs_radial_mass2_over_kphys2": float(np.max(abs(curvature)/ratio_min**2)),
            "max_phase_pressure_over_H2": float(np.max(ratio_max**4/(4*mass_over_h**2))),
            "max_H2_over_kphys2": float(np.max(1/ratio_min**2)),
            "x_final": float(x[-1])}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chains", type=Path, help="Path to authors' unpacked chains directory.")
    args = parser.parse_args()
    summary_path = HERE / "weyl_moments.json"
    if args.chains:
        data = ingest(args.chains)
        summary_path.write_text(json.dumps(data, indent=2) + "\n")
    else:
        data = json.loads(summary_path.read_text())
    models = {model: solve(model)[0](Z) for model in MODEL_NAMES}
    absolute_check = np.array([lcdm_solution(1/(1+z))/lcdm_solution(A_INIT) for z in Z])
    a = 1/(1+Z)
    assert np.allclose(models["LCDM"], OMEGA_M/(a**3*hubble(a)**2)*absolute_check, rtol=3e-9)
    for model in MODEL_NAMES:
        assert np.allclose(models[model], solve(model, tolerance=1e-12)[0](Z), rtol=1e-8)
    fits = {}
    for extraction, case in data.items():
        fits[extraction] = {m: profile(shape, case) for m, shape in models.items()}
        fits[extraction]["omega30_window"] = {m: profile(shape, case["omega30_window"])
                                              for m, shape in models.items()}
    base = data["noprior_pess"]
    # The late-time histories do not fix perturbation seeds at z=3.
    sensitivities = {}
    for model in MODEL_NAMES[1:]:
        scores = [profile(solve(model, dc, v)[0](Z), base)["chi2"]
                  for dc in (.8, 1., 1.2) for v in (.7, 1., 1.3)]
        sensitivities[model] = [min(scores), max(scores)]
    result = {"redshifts": Z.tolist(), "fits": fits, "seed_chi2_ranges": sensitivities,
              "scale_checks": {m: scale_checks(m) for m in MODEL_NAMES[1:]}}
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
