"""Fixed-hole integrated growth for redshift-dependent scalar masses; uses kerr_survey inputs."""
import argparse
import csv
import sys
import numpy as np
from scipy.constants import Julian_year, parsec
from scipy.integrate import simpson, cumulative_trapezoid
from kerr_survey import HERE, OBS, T_SOLAR, HBAR_EV_S, LOG_MASS, SPIN, M0, Z_SOURCE, RelScalar


def evaluate(previous,transfer,out):
    sys.path.insert(0,str(previous/'local-gravity'))
    sys.path.insert(0,str(transfer/'survivor'))
    from drift_limit import radius
    from survivor import trajectory, values, START, FINISH
    z=np.linspace(Z_SOURCE,3.,1025)
    n=-np.log1p(z)
    weak=values(n,trajectory(START,FINISH)(n))
    g=70*np.sqrt(.3*(1+z)**3+.7)
    histories={'fixed':(np.ones(z.size),g),'weak':(weak['mass'],67.4*weak['h'])}
    for xi in (1.2,1.8):
        r=radius(xi)
        histories[f'v10_x{xi}']=(r(0.)[0]/r(n)[0],g)
    model=RelScalar(nonrel_freq_shift=True)
    edge={m:float(model._alphasat(m,SPIN)) for m in [1,2]}
    result=[]
    for mh in [LOG_MASS-.39,LOG_MASS,LOG_MASS+.39]:
        tg=T_SOLAR*10**mh
        for name,(ratio,h) in histories.items():
            dt_dz=(1e6*parsec/1000)/(h*(1+z))
            lookback=cumulative_trapezoid(dt_dz,z,initial=0)
            for mass_ratio_at_z3 in ([1., .9, .7] if mh==LOG_MASS else [1.]):
                # Smooth illustrative accretion histories with the same terminal mass.
                times=tg*np.exp(np.log(mass_ratio_at_z3)*lookback/lookback[-1])
                al=times*M0*ratio/HBAR_EV_S
                for mode in [1,2]:
                    selected=al<edge[mode]
                    pos=np.zeros(z.size)
                    pos[selected]=[max(0,2*float(model.omega_imag(mode,a,SPIN))/t)
                                   for a,t in zip(al[selected],times[selected])]
                    assert np.isfinite(pos).all()
                    integrand=pos*dt_dz
                    fine=float(simpson(integrand,x=z))
                    coarse=float(simpson(integrand[::2],x=z[::2]))
                    assert abs(fine-coarse)<max(.02,.001*abs(fine)),(name,mode,mh,fine,coarse)
                    result.append(dict(log10_Msun=round(mh,2),spin=SPIN,history=name,mode=mode,
                                       progenitor_mass_over_observed=mass_ratio_at_z3,
                                       elapsed_Gyr=simpson(dt_dz,x=z)/(1e9*Julian_year),
                                       positive_occupation_efolds=fine,half_grid_efolds=coarse))
    with out.open('w') as f:
        writer=csv.DictWriter(f,fieldnames=result[0].keys(),lineterminator='\n')
        writer.writeheader()
        writer.writerows(result)
    for row in result:
        if row['mode']==2 and row['log10_Msun']==LOG_MASS: print(row['progenitor_mass_over_observed'],row['history'],round(row['positive_occupation_efolds'],2))

if __name__=='__main__':
    from pathlib import Path
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--previous',type=Path,default=OBS/'further-tests')
    ap.add_argument('--transfer',type=Path,default=OBS/'transfer-tests')
    ap.add_argument('--output',type=Path,default=HERE/'gain.csv')
    ar=ap.parse_args()
    evaluate(ar.previous,ar.transfer,ar.output)
