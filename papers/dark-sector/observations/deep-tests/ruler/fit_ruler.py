"""Relative isotropic linear-theory BAO template fit with explicit broadband nuisance terms."""
import argparse
import csv
from pathlib import Path

import numpy as np
from numpy.polynomial.chebyshev import chebvander
from scipy.interpolate import CubicSpline, LSQUnivariateSpline
from scipy.optimize import minimize_scalar

HERE = Path(__file__).resolve().parent
Z=(.295,.934,2.33)


def templates(rad, phys, redshift, source):
    k=source[f'{rad}_{phys}_{redshift}_k']
    return CubicSpline(np.log(k), np.log(source[f'{rad}_{phys}_{redshift}_P']))


def wiggle_guide(ref, spacing):
    # Removes smooth broadband for the AMPLITUDE nuisance only. The dilation
    # fit below uses the full reference log spectrum, without subtracting this guide.
    grid=np.arange(.006,.552,.00025)
    knots=np.arange(.025+spacing, .526, spacing)
    # Fit a spline in linear k to the gentle residual from a smooth CDM-like
    # turnover. The rough universal shape does not set the acoustic scale.
    q=grid/.21
    lt=np.log(2*np.e+1.8*q)
    trans=lt/(lt+(14.2+731/(1+62.5*q))*q*q)
    broad=.965*np.log(grid)+2*np.log(trans)
    raw=ref(np.log(grid))-broad
    guide=LSQUnivariateSpline(grid,raw,knots,k=3)
    return CubicSpline(grid,raw-guide(grid))


def fit(ref, trial, wiggle, limits, degree=4, amp_degree=1, weighting='damped'):
    low,high=limits
    k=np.linspace(low,high,max(101,int((high-low)/.0004)))
    t=2*(k-low)/(high-low)-1
    nuisance=chebvander(t,degree)
    amp=chebvander(t,amp_degree)
    # The first case is proportional to number of linear Fourier modes,
    # with representative damping. Neither is a survey covariance.
    w=k*np.exp(-.5*(4*k)**2) if weighting=='damped' else np.ones(k.shape)
    d=trial(np.log(k))
    def score(scale, details=False):
        shifted=k/scale
        delta=d-ref(np.log(shifted))
        x=np.column_stack((nuisance, wiggle(shifted)[:,None]*amp))
        b=np.linalg.lstsq(w[:,None]*x, w*delta, rcond=None)[0]
        residual=delta-x@b
        total=np.dot(w*residual,w*residual)/np.dot(w,w)
        if details:
            contrast=np.dot(w*wiggle(shifted),w*wiggle(shifted))/np.dot(w,w)
            return total**.5, (total/contrast)**.5, max(abs(residual)),b[-amp.shape[1]]
        return total
    out=minimize_scalar(score,bounds=(.98,1.02),method='bounded',options={'xatol':2e-12})
    r,frac,mx,ab=score(out.x, True)
    return out.x,r,frac,mx,ab


def main(path, dest):
    d=np.load(path)
    rows=[]; controls=[]
    specs=[(.04,.28,4,1,.075,'damped'),(.035,.23,3,1,.075,'damped'),
           (.05,.30,4,1,.075,'damped'),(.07,.27,3,1,.075,'damped'),
           (.05,.22,3,1,.075,'damped'),(.04,.28,3,1,.075,'damped'),
           (.04,.28,5,1,.075,'damped'),(.04,.28,4,0,.075,'damped'),
           (.04,.28,4,2,.075,'damped'),(.04,.28,4,1,.060,'damped'),
           (.04,.28,4,1,.100,'damped'),(.04,.28,4,1,.075,'uniform')]
    for param in ('reference','weak'):
        for z in Z:
            ref=templates(param,'reference',z,d); trial=templates(param,'weak',z,d)
            for si, (lo,hi,deg,amp,spacing,w) in enumerate(specs):
                guide=wiggle_guide(ref,spacing)
                a,r,frac,mx,ab=fit(ref,trial,guide,(lo,hi),deg,amp,w)
                rows.append(dict(parameters=param,z=z,specification=si,k_lo=lo,k_hi=hi,
                                 broadband_degree=deg,amplitude_degree=amp,amplitude_guide_knot_spacing=spacing,
                                 weighting=w,alpha_k=a,shift_pct=100*(a-1),rms_logP_residual=r,
                                 residual_as_fraction_wiggle_rms=frac,max_abs_logP_residual=mx,amplitude_change=ab))
            guide=wiggle_guide(ref,.075)
            for inj in (1.,.995,1.005):
                # Add an exactly representable smooth distortion at nonzero
                # injection. It is independent of the shifted reference wiggles.
                def transformed(logk):
                    k=np.exp(logk)
                    smooth=0 if inj==1 else .04+.12*k-.16*k*k
                    return ref(logk-np.log(inj))+smooth
                a,*_=fit(ref,transformed,guide,(.04,.28))
                controls.append(dict(parameters=param,z=z,injection_target='reference',injected=inj,recovered=a,error=a-inj))
                assert abs(a-inj)<3e-8
            base_alpha = fit(ref,trial,guide,(.04,.28))[0]
            for inj in (.995,1.005):
                # Inject a WIGGLE-ONLY shift into the actual weak spectrum.
                # The true weak broadband and original mismatches remain present.
                def injected_weak(logk):
                    k = np.exp(logk)
                    return trial(logk) + guide(k/inj) - guide(k)
                recovered = fit(ref,injected_weak,guide,(.04,.28))[0] / base_alpha
                controls.append(dict(parameters=param,z=z,injection_target="weak_wiggles",injected=inj,
                                     recovered=recovered,error=recovered-inj))
    dest.mkdir(parents=True,exist_ok=True)
    for name,table in [('ruler-fits.csv',rows),('ruler-controls.csv',controls)]:
        with (dest/name).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=table[0],lineterminator='\n');w.writeheader();w.writerows(table)
    for r in rows:
        if r['specification']==0:
            print(r['parameters'],r['z'],r['shift_pct'],r['rms_logP_residual'],r['residual_as_fraction_wiggle_rms'],r['amplitude_change'])
    print('min-max',min(r['shift_pct'] for r in rows),max(r['shift_pct'] for r in rows))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--spectra',type=Path,default=HERE/'matter.npz')
    p.add_argument('--output',type=Path,default=HERE)
    a=p.parse_args();main(a.spectra,a.output)
