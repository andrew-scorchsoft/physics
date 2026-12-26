#!/usr/bin/env python3
"""Train each cosmology on high-ell TT + lowT + lowE and calibration; assess conditional TE and EE."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.linalg import cho_factor, cho_solve, solve_triangular
from scipy.optimize import minimize
from cmb_likelihood import Planck
from certify import TIGHT, partition
from fit_spectra import NAMES, SEED, STEPS, Solver, solve, spectrum


class Training:
    high_label = "Marginal high-ell TT"

    def __init__(self, joint):
        self.joint = joint
        self.compress = joint.compress
        self.test_loglike = joint.test_loglike
        self.channel_chi2 = joint.channel_chi2

    def costs(self, vector, calibration=1., continuous=False):
        costs = self.joint.costs(vector, calibration, continuous)
        residual = self.joint.v['data'][:215] - vector[:215] / calibration**2
        white = solve_triangular(self.joint.L[:215, :215], residual, lower=True)
        costs[0] = white @ white
        return costs


def score(joint, projected, calibration):
    r = joint.v['data'] - projected[:613] / calibration**2
    cov = joint.cov
    cross = cov[215:, :215]
    inv = cho_factor(cov[:215, :215], lower=True)
    shifted = r[215:] - cross @ cho_solve(inv, r[:215])
    complement = cov[215:, 215:] - cross @ cho_solve(inv, cross.T)
    conditional = float(shifted @ cho_solve(cho_factor(complement,lower=True), shifted))
    parts = partition(joint, projected, calibration)
    if abs(sum(parts[1:]) - conditional) > 1.e-7:
        raise ArithmeticError("Schur complement differs from full covariance whitening")
    return conditional, parts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('model', choices=['weak','reference'])
    parser.add_argument('--binary', type=Path, required=True)
    parser.add_argument('--class-source', type=Path, required=True)
    parser.add_argument('--cache', type=Path, required=True)
    parser.add_argument('--workers', type=int, default=2)
    parser.add_argument('--iterations', type=int, default=4)
    args = parser.parse_args()
    out = Path(__file__).resolve().parent/'holdout'
    out.mkdir(exist_ok=True)
    joint = Planck()
    train = Training(joint)
    nominal = Solver(args.binary, args.class_source, args.cache)
    # The common seed and all likelihood evaluations in this fit exclude high-ell TE, EE.
    result = solve(train, nominal, args.model, SEED.copy(), out, args.workers, args.iterations)
    point = np.array([result['parameters'][key] for key in NAMES])
    tighter = Solver(args.binary, args.class_source, args.cache, precision=TIGHT, lmax=3100)
    vec = train.compress(spectrum(tighter.run(point,args.model)))
    j = np.load(out/(args.model+'_fit_spectra.npz'))['derivative']

    def cost(s):
        return sum(train.costs(vec+j@s[:6], point[6]+s[6]*STEPS[6], True))

    fit = minimize(cost, np.zeros(7), method='L-BFGS-B', bounds=[(-.6,.6)]*7,
                   options=dict(gtol=2.e-6, ftol=2.e-14, maxiter=180, eps=1.e-5))
    proposed = point + STEPS*fit.x
    new = train.compress(spectrum(tighter.run(proposed,args.model)))
    if sum(train.costs(new,proposed[6],True)) < sum(train.costs(vec,point[6],True)):
        point, vec = proposed, new
    conditional,parts = score(joint,vec,point[6])
    train_terms = train.costs(vec,point[6])
    output = dict(model=args.model,parameters=dict(zip(NAMES,point.tolist())),
                  train_components=train_terms.tolist(), train_total=float(sum(train_terms)),
                  heldout_high_l_TE_EE_given_TT=conditional,
                  joint_high_l_TT_TE_given_TT_EE_given_TT_TE=parts,
                  native_joint_total=float(sum(joint.costs(vec,point[6]))),
                  report='Plug-in predictions at TT+lowT+lowE+calibration fit; parameters not integrated.')
    (out/(args.model+'_prediction.json')).write_text(json.dumps(output,indent=2)+'\n')
    print(json.dumps(output,indent=2))


if __name__=='__main__':
    main()
