"""Cross-check the thermal spectra, area bounds and the two shear channels.

Run after area.py, thermal.py, uniform.py and hair.py. All extensive costs
are for real spatial channels with the common beta*A factor divided out.
"""
import csv
from pathlib import Path
import numpy as np
from scipy.integrate import quad


def table(name):
    return np.genfromtxt(Path(__file__).with_name(name+'.csv'), names=True, delimiter=',')


def recover(cost1, cost2, k):
    return (1/cost1-1/cost2)/(2*k*k)


def main():
    t = table('thermal')
    u = table('uniform')
    hair = table('hair')
    scale = table('area')
    t = t[(t['even_tests']==8)&(t['omega_cut']==4096)]
    rows = []
    for k in [.25, .125, .0625]:
        pair = t[(t['k']==k)&np.isin(t['Z'], [.6, 1.2])]['BKM_cost']
        reconstructed = recover(*pair, k)
        target = scale[scale['k']==k][0]
        assert abs(reconstructed-target['estimate']) < 2e-9
        # Remove or add any true static contribution to the time covariance.
        shifted = 1/(1/pair+2*13.7)
        assert abs(recover(*shifted, k)-reconstructed) < 2e-11
        assert reconstructed <= target['area'] <= reconstructed*np.cosh(k*1.2)**2
        for left,right in [(.5,1.), (1.,1.5), (.5,1.5)]:
            costs = t[(t['k']==k)&np.isin(t['Z'], [left,right])]['BKM_cost']
            R = u[np.isin(u['z'],[left,right])]['spectral']
            b = u[np.isin(u['z'],[left,right])]['true_b']
            exact = quad(lambda x: 1/(x*x*(1-x**3)), *b)[0]
            ratio = 2*(R[1]-R[0])*recover(*costs,k)/(right-left)**2
            lim = 2*(R[1]-R[0])*exact/(right-left)**2
            assert 1/np.cosh(k*right)**2 <= ratio <= lim and lim >= 1.
            rows.append([k, left, right, ratio, lim, reconstructed, target['area']])
    # The known geometry differs with bulk scalar matter, but the same
    # normalisation-free redshift identity holds when static atoms are absent.
    assert np.max(abs(np.exp(-hair['R']/hair['S_limit'])-hair['f'])) < 1e-11
    assert np.max(abs(np.exp(-6*u['spectral'])-u['true_f'])) < 1e-10
    with Path(__file__).with_suffix('.csv').open('w', newline='') as out:
        tab=csv.writer(out)
        tab.writerow('k left right product_ratio limit_ratio J_06_12 area_06_12'.split())
        tab.writerows([[f'{x:.12g}' for x in row] for row in rows])
    print('Spectral, static-atom, inequality and redshift checks passed.')


if __name__=='__main__':
    main()
