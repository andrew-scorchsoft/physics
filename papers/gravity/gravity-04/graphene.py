"""An approximate refit of the measured 60 K Lorenz peaks.

Crossno et al., arXiv:1509.04713, page 4, Fig. 3C. The input is a
manual reading of selected marker centres, NOT the authors' data.
See README for the axes/cropping and limitations. No fit to dashed lines.
Use k_B in eV/K, hbar in eV s, velocities in m/s, n in 10^10 cm^-2.
"""
import csv
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from scipy.special import zeta

KB = 8.617333262145e-5
HBAR = 6.582119569509e-16
TEMP = 60.
THERMAL = KB*TEMP
VF = 1.e6
CT = 4*3/(16*np.pi**2)
WMAX = (4*np.pi**5/27)*CT*THERMAL**3/(HBAR*VF)**2/1.e12
WDIRAC = (9*zeta(3)/np.pi)*THERMAL**3/(HBAR*VF)**2/1.e12
ROOT = Path(__file__).resolve().parent


def markers():
    with (ROOT/'graphene-markers.csv').open() as f:
        points = list(csv.DictReader(f))
    for sample in ('S1','S2'):
        xy = np.array([[float(p['x']),float(p['y'])] for p in points if p['sample']==sample])
        # Horizontal ticks ±2 separated by 702 pixels; vertical 0,20 by 1218.
        yield sample, (xy[:,0]-364.5)/175.5, (1315.-xy[:,1])/60.9


def profile(n, amp, width, centre=0., background=0.):
    return background+amp/(1+((n-centre)/width)**2)**2


def fit(n, r, free_centre=False, background=0.):
    def err(x):
        return profile(n, *x, background=background)-r
    sol = least_squares(err,[max(r), .6]+([0.] if free_centre else []),
                        bounds=([0.,.02]+([-.4] if free_centre else []),
                                [100.,5.]+([.4] if free_centre else [])),
                        ftol=1e-13, xtol=1e-13, gtol=1e-12)
    assert sol.success
    amp, width = sol.x[:2]
    centre = sol.x[2] if free_centre else 0.
    # 10^10 cm^-2 = 100 per square micrometre
    W = np.pi/np.sqrt(3)*THERMAL*100*width*np.sqrt(amp)
    return [amp,width,centre,W,W/WMAX,VF*np.sqrt(WMAX/W),
            np.sqrt(np.mean(err(sol.x)**2))]


def main():
    print('Enthalpy scales, clean reference and massless fermions',WMAX,WDIRAC)
    rows=[]
    for sample,n,r in markers():
        shift = 6./175.5  # one source pixel in density units
        dy = 6./60.9
        for name,nn,rr,centre,bg in [
                ('fixed',n,r,False,0.),('floating',n,r,True,0.),
                ('floor1',n,r,False,1.),
                ('negative',n[n<0],r[n<0],False,0.),
                ('positive',n[n>0],r[n>0],False,0.),
                ('contract',np.sign(n)*np.maximum(0,abs(n)-shift),r-dy,False,0.),
                ('expand',n+shift*np.sign(n),r+dy,False,0.)]:
            ans=fit(nn,rr,centre,bg)
            rows.append([sample,name,len(nn),*ans])
            print(sample,name,np.round(ans,4))
        # Verify a separate leave-one-marker-out sensitivity analysis.
        for i in range(len(n)):
            rows.append([sample,'omit_'+str(i+1),len(n)-1,
                         *fit(np.delete(n,i),np.delete(r,i))])
    with (ROOT/'graphene.csv').open('w', newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('sample scenario markers amplitude n0 centre H_eV_um2 ratio_to_clean critical_speed rms'.split())
        for row in rows:w.writerow([*row[:3],*[f'{v:.10g}' for v in row[3:]]])
    assert len(rows)==53 and all(row[3]>0 and row[4]>0 for row in rows)
    for row in rows:
        # Integral of fitted profile over the whole axis (without a floor).
        # Independent consistency of H via fitted area and central height.
        area=np.pi*row[3]*row[4]/2
        np.testing.assert_allclose(200*THERMAL*area/np.sqrt(3*row[3]),row[6])
    product_test()
    assert all(row[7]>1 for row in rows)


def product_test():
    # Lucas et al., arXiv:1510.01738 Fig 1, 1224x1584 page 4.
    # Read red trend centres approximately at the indicated x positions.
    # Pixel coordinates, top left origin. The extra 5 pixels are a chosen
    # readout stress test on each y coordinate, NOT experimental errors.
    samples=[(0,399,341,913,215), (-100,360,338,874,297), (100,438,335,952,299),
             (-150,341,333,854,328), (150,458,331,972,337)]
    def product(y1,y2,dy):
        return (377.5-y1-dy)/108*(377.5-y2-dy)/21.6
    out=[]
    for n,x1,y1,x2,y2 in samples:
        sigma,kappa=(377.5-y1)/108,(377.5-y2)/21.6
        ratio=product(y1,y2,0)/product(341,215,0)
        low=product(y1,y2,5)/product(341,215,-5) if n else 1.
        high=product(y1,y2,-5)/product(341,215,5) if n else 1.
        out.append([n,x1,y1,x2,y2,sigma,kappa,ratio,low,high])
        if n:assert low < ratio < high < 1
    with (ROOT/'product.csv').open('w', newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('n_per_um2 x_sigma y_sigma x_kappa y_kappa sigma_mS kappa_nW_K relative_product low high'.split())
        for row in out:w.writerow([f'{v:.7g}' for v in row])


if __name__=='__main__':
    main()
