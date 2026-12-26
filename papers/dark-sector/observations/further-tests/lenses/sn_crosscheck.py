"""Break the time-delay distance degeneracy with an external, uncalibrated Hubble diagram."""
import argparse
import csv
import hashlib
from pathlib import Path

import numpy as np
from scipy.linalg import cholesky, solve_triangular
from scipy.optimize import minimize_scalar

REF_MATTER = 0.2974618194
GAMMAS = [0, .01, .025, .05, .1, .2, .3, .5, .75, 1.]
INPUTS = {
    'sn.dat': '1cb0fc379ef066afdc2ffd1857681cc478024570d8a3eba284fb645775198cf8',
    'cov.dat': 'abf806d966485e64afdb359c87bffc0ecc00d05eff0a31ced66f247385df0fdc',
}


def run(data):
    for filename, expected in INPUTS.items():
        assert hashlib.sha256((data/filename).read_bytes()).hexdigest() == expected
    table = np.genfromtxt(data/'sn.dat', names=True, dtype=None, encoding='utf-8')
    with (data/'cov.dat').open() as file:
        n = int(file.readline())
        cov = np.loadtxt(file).reshape(n,n)
    mask = (table['zHD'] > .01) & (table['zHD'] <= 1.789)
    m = table['m_b_corr'][mask]
    z = table['zHD'][mask]
    zhel = table['zHEL'][mask]
    cov = (.5*(cov + cov.T))[np.ix_(mask,mask)]
    lower = cholesky(cov,lower=True)
    def white(vector):
        return solve_triangular(lower, vector, lower=True, check_finite=False)
    one = white(np.ones_like(m))
    nodes, weights = np.polynomial.legendre.leggauss(32)
    distance_nodes = (z[:,None]/2 * (nodes+1)+1)**3 - 1
    def profiled(matter, gamma):
        comoving = z/2 * ((1/np.sqrt(1+matter*distance_nodes)) @ weights)
        prediction = 5*np.log10((1+zhel)*comoving/(1+gamma*comoving))
        r = white(m-prediction)
        r -= one * (one@r)/(one@one)
        return r@r

    output = []
    for g in GAMMAS:
        opt = minimize_scalar(lambda om:profiled(om,g),bounds=(.05,.8),method='bounded',options={'xatol':1e-10})
        om = min([.05,opt.x,.8],key=lambda x:profiled(x,g))
        fixed, fitted = profiled(REF_MATTER,g), profiled(om,g)
        if g==0:
            fixed0,fitted0=fixed,fitted
        output.append([g, len(z),len(np.unique(table['CID'][mask])),min(z),max(z),REF_MATTER,fixed,fixed-fixed0,om,fitted,fitted-fitted0])
    dest = Path(__file__).with_name('sn-crosscheck.csv')
    with dest.open('w') as file:
        writer=csv.writer(file, lineterminator='\n')
        writer.writerow(['gamma','n','uniqueCID','min_z','max_z','fixed_Omega','fixed_chi2','fixed_delta','fitted_Omega','fitted_chi2','fitted_delta'])
        writer.writerows(output)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('data',type=Path)
    run(parser.parse_args().data)
