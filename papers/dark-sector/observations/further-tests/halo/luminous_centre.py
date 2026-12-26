"""Conserving toy response of the luminous and dark centres of an assembled halo.

The relative displacement X is the long-wavelength displacement convergence.
Its peculiar relative velocity divergence is X'. Two initially coincident and
internally coherent clouds inherit freely evolving baryon and phase velocities.
An equal/opposite internal force damps centroid velocity differences. Outputs
illustrative assembly windows, not a population model for BOSS galaxies.
"""
import csv
import json
from functools import lru_cache
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
from halo_memory import OUT, BINS, OB, OC, backgrounds, hubble, intervals, rates, response


def luminous(bg,z,zf,ratio,omega_ratio,damping,frequency_law='fixed_ratio',initial_offset=0.):
    n, nf=-np.log1p(z),-np.log1p(zf)
    x,db,_,dc,_=bg(n)
    _,_,bf,_,cf=bg(nf)
    # A homologous core density following the evolving critical density. This
    # specifies the toy binding law; alternative constant physical frequency below.
    def rhs(t,y):
        X,Vb,Vc=y
        xx,dbb,_,dcc,_=bg(t)
        _,h,d,S,F=rates(t,xx,dbb,dcc)
        q=ratio/(ratio+xx)
        omega=(omega_ratio if frequency_law=='fixed_ratio' else
               omega_ratio*hubble(np.exp(nf))/hubble(np.exp(t)))
        lock=omega**2*X+2*damping*omega*(Vc-Vb)
        return [Vc-Vb,S-(2+h)*Vb+q*lock,
                S+F-(2+h+d)*Vc-(1-q)*lock]
    res=solve_ivp(rhs,(nf,n),[initial_offset,bf,cf],rtol=8e-10,atol=4e-12,
                  method='DOP853')
    assert res.success
    X,Vb,Vc=res.y[:,-1]
    q=ratio/(ratio+x)
    ref=response(bg,z,zf,ratio,'inherited')
    verr=abs(((1-q)*Vb+q*Vc)/ref['velocity']-1.)
    return (OB*db+OC*dc/x)/Vb,verr


def main():
    out={}
    table=[]
    maxerr=0
    for xi in (1.2,1.8):
        bg=backgrounds(xi)
        out[str(xi)]={}
        for label,z in BINS.items():
            band=intervals(label)
            spec=[]
            for omega,gamma,law in [(w,g,'fixed_ratio') for w,g in
                                    ((5.,.5),(10.,.5),(20.,.5),(10.,1.),(10.,0.))]+[
                                        (10.,.5,'fixed_physical_frequency')]:
                @lru_cache(maxsize=None)
                def run(zf):
                    return luminous(bg,z,zf,OC/OB,omega,gamma,frequency_law=law)
                grid=np.linspace(z,3.,64)
                eg=np.array([run(zf)[0] for zf in grid])
                maxerr=max(maxerr,max(run(zf)[1] for zf in grid))
                roots=[]
                for edge in band[[0,-1]]:
                    sign=eg-edge
                    crossing=np.where(sign[1:]*sign[:-1]<0)[0]
                    for i in crossing:
                        roots.append(brentq(lambda t:run(t)[0]-edge,grid[i],grid[i+1]))
                bounds=[z,*sorted(roots),3.]
                within=[]
                for i in range(len(bounds)-1):
                    mid=(bounds[i]+bounds[i+1])/2
                    if band[0]<=run(mid)[0]<=band[-1]:
                        within.append(bounds[i:i+2])
                elapsed=[]
                for first,last in within:
                    elapsed.append(quad(lambda t:1/((1+t)*hubble(1/(1+t))),first,last)[0])
                spec.append(dict(omega_over_H_at_formation=omega,damping_ratio=gamma,frequency_law=law,
                                 zf_inside95=within,width_H0_inverse=elapsed,
                                 width_Gyr_for_H0_70=[w*977.79222168/70 for w in elapsed]))
                for zf in (z,.65,.8,1.,1.5,2.):
                    value,_=run(zf)
                    table.append(dict(xi=xi,sample=label,z=z,zf=zf,
                                      omega_over_H_at_formation=omega,damping_ratio=gamma,frequency_law=law,
                                      EG_bright=value,in_95=bool(band[0]<=value<=band[-1])))
            out[str(xi)][label]=spec
    out['max_com_relative_error']=maxerr
    assert maxerr<1e-7
    (OUT/'luminous_results.json').write_text(json.dumps(out,indent=2)+'\n')
    with (OUT/'luminous_examples.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=table[0])
        w.writeheader()
        w.writerows(table)


if __name__=='__main__':
    main()
