"""Test classical covariance compatibility of the released Planck TT/TE/EE bandpowers.
The reference model has one arbitrary covariance per band. This is an identifiability
check for these summaries, not a physical model of the formation of acoustic peaks.
"""
from pathlib import Path
import json
import numpy as np

DIR = Path(__file__).resolve().parent

def main():
    spectra = [np.loadtxt(DIR / f'{name}.txt') for name in ('TT','TE','EE')]
    tt, te, ee = ({row[0]: row for row in data} for data in spectra)
    centres = sorted(tt.keys() & te.keys() & ee.keys())
    rows, changed = [], []
    for ell in centres:
        t, x, e = tt[ell][1], te[ell][1], ee[ell][1]
        assert t > 0
        minimum_e = x*x/t
        change = max(0., minimum_e-e)
        if change:
            changed.append({'ell':ell, 'EE':e, 'sigma_EE':ee[ell][3], 'required_EE':minimum_e,
                            'change_in_quoted_EE_errors':change/ee[ell][3]})
        # With independent standard normal U,V, take T=alpha U and E=beta U+gamma V.
        alpha = np.sqrt(t)
        beta = x/alpha
        gamma = np.sqrt(max(e-minimum_e,0.))
        factor = np.array([[alpha,0.],[beta,gamma]])
        target = np.array([[t,x],[x,max(e,minimum_e)]])
        assert np.allclose(factor @ factor.T,target,rtol=3e-12,atol=1e-12)
        rows.append((ell,t,x,e,ee[ell][3],alpha,beta,gamma,change))
    rows = np.array(rows)
    np.savetxt(DIR/'band_check.csv',rows,delimiter=',',header='ell,TT,TE,EE,sigma_EE,alpha,beta,gamma,EE_adjustment',comments='')
    valid = rows[:,8] == 0
    rho = rows[valid,2]/np.sqrt(rows[valid,1]*rows[valid,3])
    summary={'matched_centres':len(centres),'exact_positive_covariances':int(sum(valid)),
             'nonpositive_central_values':changed,'rho_min_max_among_admissible_point_estimates':[float(rho.min()),float(rho.max())],
             'negative_TE_exact_bins':int(sum(rows[valid,2]<0)),
             'point_estimate_TE_sign_changes':int(sum(np.diff(np.sign(rows[:,2]))!=0))}
    print(json.dumps(summary,indent=2))
if __name__ == '__main__':
    main()
