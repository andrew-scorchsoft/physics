"""Recover the released Liu et al. measured-flux profile and its Monte Carlo threshold.
Usage: python forest_profile.py PATH_TO_lya-mfdm/plots --output-dir .
The scripts need the two pinned PDFs listed in README. Dependencies: pymupdf, numpy, scipy.
"""
import argparse
import csv
import hashlib
from pathlib import Path
import re
import pymupdf
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

PROFILE = 'neyman_pure_fdm_with_patchy_profile_fast.pdf'
INFO = 'neyman_pure_fdm_with_patchy_95CL_info_fast.pdf'
HASHES = {PROFILE:'4011921de7e327b45b2473cb006dc4dad4874f14bcca53eaec6c0b5b0ffa928d',
          INFO:'d358b63e4ce7a2661c0285127cc806b9b3696e31f4c321250a39b9b8416d0673'}

def extract(folder):
    for name, checksum in HASHES.items():
        if hashlib.sha256((folder/name).read_bytes()).hexdigest() != checksum:
            raise ValueError(f'Unexpected release bytes for {name}')
    with pymupdf.open(folder/PROFILE) as doc:
        paths = doc[0].get_drawings()
    # The author drew 40 fixed-mass grid points. Select their two coloured polylines.
    curves = [g for g in paths if g['type']=='s' and len(g['items'])==39 and
              all(it[0]=='l' for it in g['items']) and g['rect'].width>400]
    assert len(curves)==2
    # Axis ticks are horizontal six-point strokes. Their calibrated values from bottom to top
    # are 0, 1, 10, 100 in Matplotlib's symlog(linthresh=5,base=10,linscale=1).
    ticks = sorted({round(g['items'][0][1].y,4) for g in paths if g['type'] in ('s','fs') and
                    len(g['items'])==1 and g['items'][0][0]=='l' and g['rect'].height<0.001
                    and abs(g['rect'].width-6)<0.001 and abs(g['rect'].x0-56.7)<0.01},reverse=True)
    assert len(ticks)==4
    y0,y1,y10,y100=ticks
    lin=1/(1-10**(-1)); threshold=5.
    def invert(y):
        # First convert to the axis's linear extension t, in units of a tick from 0 to 1.
        t=(y0-y)/(y0-y1)
        return np.where(t <=threshold,t, threshold*10**(lin*(t/threshold-1)))
    assert np.allclose(invert(np.array(ticks)),[0,1,10,100],rtol=5e-5)
    m=np.linspace(-23,-19,40); values=[]
    for g in sorted(curves,key=lambda g:g['color'][0]):
        xy=np.array([g['items'][0][1],*(item[2] for item in g['items'])]);
        assert np.max(abs(np.diff(xy[:,0])-np.mean(np.diff(xy[:,0]))))<1e-3
        values.append(invert(xy[:,1]))
    t,q=values
    # This reproduces the authors' cubic-spline roots of q95 - t_obs, not a Wilks cutoff.
    roots=CubicSpline(m,q-t).roots(extrapolate=False); assert len(roots)==1
    with pymupdf.open(folder/INFO) as doc: txt=doc[0].get_text()
    quoted=float(re.search(r'(-\d+\.\d+)\s*<\s*log10',txt).group(1)); assert abs(roots[0]-quoted)<5.1e-4
    return m,t,q,roots[0]

def main():
    arg=argparse.ArgumentParser();arg.add_argument('plots',type=Path);arg.add_argument('--output-dir',type=Path,default=Path('.'));a=arg.parse_args();a.output_dir.mkdir(exist_ok=True,parents=True)
    lm,t,q,lower=extract(a.plots)
    with (a.output_dir/'pure_fdm_profile.csv').open('w') as file:
        w=csv.writer(file);w.writerow(['log10_mass_eV','t_obs','neyman_q95']);w.writerows(zip(lm,t,q))
    print(f'Calibrated crossing log10(m/eV)={lower:.6f}, m={10**lower:.6g} eV')
    for mass in (1e-22,1e-21,2e-21,1e-20,3e-20,1e-19):
        u=np.log10(mass); ix=np.argmin(abs(lm-u));print(f'{mass:.4g}: t={np.interp(u,lm,t):.4f} q={np.interp(u,lm,q):.4f} (log-mass linear interpolation); nearest grid {lm[ix]:.4f}: t={t[ix]:.4f}, q={q[ix]:.4f}.')
if __name__=='__main__':main()
