"""Configuration-space peak-displacement diagnostic from directly transformed full spectra."""
import csv
from pathlib import Path
import numpy as np
from scipy.integrate import simpson
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar

from fit_ruler import HERE, Z, templates


def profile(power, smoothing):
    k=np.linspace(.0004,.595,2601)
    r=np.arange(65.,144.001,.125)
    taper=np.ones(len(k))
    edges=k>.45
    taper[edges]=(.5+.5*np.cos(np.pi*(k[edges]-.45)/(.595-.45)))
    # Common Gaussian damping and a differentiable high-k cutoff suppress ringing.
    value=k*np.exp(power(np.log(k))-.5*(smoothing*k)**2)*taper
    profile=r*simpson(value[:,None]*np.sin(k[:,None]*r[None,:]),x=k,axis=0)/(2*np.pi**2)
    return CubicSpline(r,profile)


def fit(ref,trial,window,degree,tilt=False):
    x=np.linspace(*window,450)
    t=2*(x-window[0])/(window[1]-window[0])-1
    broad=np.polynomial.chebyshev.chebvander(t,degree)
    y=trial(x)
    def score(a):
        p=ref(x*a)
        design=np.column_stack((p,t*p,broad) if tilt else (p,broad))
        b=np.linalg.lstsq(design,y,rcond=None)[0]
        return np.mean((y-design@b)**2)
    sol=minimize_scalar(score,bounds=(.98,1.02),method="bounded",options={"xatol":2e-12})
    return sol.x


def main():
    spec=np.load(HERE/"matter.npz")
    rows=[]
    for p in ("weak","reference"):
        for z in Z:
            ref,trial=(templates(p,f,z,spec) for f in ("reference","weak"))
            for sig in (3.,5.,8.):
                rp,wp=profile(ref,sig),profile(trial,sig)
                # A common k-space taper and damping can alter the response of
                # the correlation peak to dilation. Measure that transfer.
                pro={a:profile(lambda x,a=a:ref(x-np.log(a)),sig) for a in (.995,1.005)}
                for lo,hi,deg,tilt in ((lo,hi,deg,tilt) for lo,hi,deg in ((75.,130.,2),(80.,122.,2),(82.,120.,3)) for tilt in (False,True)):
                    a=fit(rp,wp,(lo,hi),deg,tilt)
                    inj={j:fit(rp,v,(lo,hi),deg,tilt) for j,v in pro.items()}
                    gain=(inj[1.005]-inj[.995])/.01
                    null=fit(rp,rp,(lo,hi),deg,tilt)
                    assert abs(null-1)<3e-8
                    if not tilt: assert .6<gain<1.4
                    rows.append(dict(parameters=p,z=z,amplitude_tilt=tilt,gaussian_damping_hinvMpc=sig,r_lo=lo,r_hi=hi,
                                     broadband_degree=deg,raw_shift_pct=100*(a-1),
                                     local_injection_response=gain,corrected_shift_pct=100*(a-null)/gain,
                                     recovered_minus=inj[.995],recovered_plus=inj[1.005],self_alpha=null))
    with (HERE/"correlation-fits.csv").open('w',newline='') as f:
        out=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n');out.writeheader();out.writerows(rows)
    print('control_gain_range',min(v['local_injection_response'] for v in rows),max(v['local_injection_response'] for v in rows))
    print('shift_pct_range',min(v['corrected_shift_pct'] for v in rows),max(v['corrected_shift_pct'] for v in rows))
    for r in rows:
        if r['z']==.934 and r['r_lo']==75 and r['gaussian_damping_hinvMpc']==5 and not r['amplitude_tilt']: print(r)


if __name__=='__main__':
    main()
