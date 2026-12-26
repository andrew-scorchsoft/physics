"""Cosmological mass histories mapped to two scalar superradiant modes of Q2237+305.

Run with Python, scipy, numpy and SuperRad 0.3.0 in a checkout of the paper.
"""
import argparse
import csv
import sys
from pathlib import Path
import numpy as np
from scipy.constants import hbar, electron_volt, Julian_year
from scipy.optimize import brentq
from superrad.rel_sca_cloud import RelScalar

HERE = Path(__file__).resolve().parent
OBS = HERE.parents[1]
# IAU nominal solar mass parameter divided by c^3 in seconds.
T_SOLAR = 1.3271244e20/299792458.0**3
HBAR_EV_S = hbar/electron_volt
Z_SOURCE = 1.695
LOG_MASS = 9.08
SPIN = .74
M0 = 3e-20


def histories(previous, transfer):
    sys.path.insert(0,str(previous/'local-gravity'))
    sys.path.insert(0,str(transfer/'survivor'))
    from drift_limit import radius
    from survivor import values, trajectory, START, FINISH
    n = -np.log1p(Z_SOURCE)
    result = {'fixed':1.0}
    for x in (1.2,1.8):
        r=radius(x)
        result[f'v10_x{x}']=float(r(0.)[0]/r(n)[0])
    s=trajectory(START,FINISH)
    result['weak']=float(values(n,s(n))['mass'])
    return result


def mode_rows(model, mass, spin, multiplier, particle_mass):
    tg=T_SOLAR*mass
    alpha=particle_mass*multiplier*tg/HBAR_EV_S
    horizon=spin/(2*(1+np.sqrt(1-spin**2)))
    for mode in (1,2):
        # SuperRad's public domain covers the growing branches, so locate the bound-state
        # endpoint first. Do not turn an unavailable/disallowed mode into a growth time.
        edge=float(model._alphasat(mode,spin))
        hydrogen=brentq(lambda a: a*(1-a*a/(2*(mode+1)**2))-mode*horizon,.001,1.5)
        assert abs(hydrogen-edge)/edge<.025
        growth = False
        time_one = None
        if alpha < edge:
            wr=float(model.omega_real(mode,alpha,spin,0))
            wi=float(model.omega_imag(mode,alpha,spin))
            if not np.isfinite(wr+wi) or wi<=0 or wr>=mode*horizon:
                raise ArithmeticError((mode,alpha,edge,spin,wr,wi))
            growth=True
            # Wave amplitude grows as exp(wi*t/tg), occupation at twice the rate.
            time_one=tg/(2*wi*Julian_year)
        yield dict(mode=mode,alpha=alpha,alpha_edge=edge,hydrogenic_edge=hydrogen,
                   edge_z0_eV=edge*HBAR_EV_S/(tg*multiplier),growing=growth,
                   occupation_efold_years=time_one,years_for_200_efolds=200*time_one if growth else None)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--previous',type=Path,default=OBS/'further-tests')
    p.add_argument('--transfer',type=Path,default=OBS/'transfer-tests')
    p.add_argument('--output',type=Path,default=HERE/'results.csv')
    args=p.parse_args()
    ratios=histories(args.previous,args.transfer)
    model=RelScalar(nonrel_freq_shift=True)
    rows=[]
    for logmass in (LOG_MASS-.39,LOG_MASS,LOG_MASS+.39):
        for spin in (.65,SPIN,.80):
            for name,factor in ratios.items():
                for row in mode_rows(model,10**logmass,spin,factor,M0):
                    rows.append(dict(log10_Msun=round(logmass,2),spin=spin,history=name,m_over_m0=factor,**row))
    with args.output.open('w') as f:
        out=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator='\n')
        out.writeheader()
        out.writerows(rows)
    for r in rows:
        if r['log10_Msun']==LOG_MASS and r['spin']==SPIN:
            print(r['history'],r['mode'],r['m_over_m0'],r['edge_z0_eV'],r['years_for_200_efolds'])

if __name__=='__main__':
    main()
