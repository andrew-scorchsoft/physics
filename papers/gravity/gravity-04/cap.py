"""A charged horizon speed bound from samples, including raw data boxes.

Input comes from direct static integrals, independently of response.py's
wave test. Inversion only uses its enclosure routine and the observables.
Units b_h=1. Each test window has length 1/2 in optical distance.
"""
from pathlib import Path
import csv
import numpy as np
from scipy.integrate import solve_ivp
from pair import fields, EPS, Q, C0, GAMMA, H
from response import enclose


def solve(e):
    def flow(z,y):
        b=y[0]
        s=fields(b,e)
        return s['v'], C0*b**2, Q**2*C0/(s['Z']*s['C']**2)
    sol=solve_ivp(flow,[0,6],[0.,0.,0.],method='DOP853',dense_output=True,
                  max_step=.025,rtol=5.e-14,atol=1.e-15)
    assert sol.success
    return sol.sol


def estimate(r,t,density,err):
    r,t=r[1:],t[1:]
    _,upper,_,_=enclose(r,t,err,err,raw=True)
    f=np.r_[1.,upper]
    r=np.r_[0.,r]
    def cap(j,k):
        i=2*j-k
        dz=(k-j)/density
        a=np.sqrt(max(0.,(r[j]-r[i]-2*err)/(GAMMA*H*dz)))
        deficit=dz-(r[k]-r[j]+2*err)/(GAMMA*H)
        if deficit<=0:return .75
        integral=sum(f[j:k])/density
        return min(.75,.75*(1+a)/(1+a+a*a)*integral/deficit)
    return np.array([cap(j,j+density//2) for j in range(density//2,len(r)-density//2,density//2)])


def main():
    rows=[]
    for e in EPS:
        sol=solve(e)
        truth=GAMMA/(4*fields(1,e)['q'])
        for density in (100,400,1600):
            b,r,p=sol(np.arange(6*density+1)/density)
            t=p/(1+p)
            result=[estimate(r,t,density,err) for err in (0.,1e-8,1e-6,1e-4)]
            assert np.min(result)>truth
            assert np.min(np.diff(result,axis=0))>=-1.e-12
            print(e,density,truth,'best upper bounds',np.min(result,axis=1))
            for j,caps in enumerate(zip(*result)):
                rows.append([e,density,(j+1)/2,truth,*caps])
        assert np.min(result[0])-truth<.003
    assert np.min(result[2])<GAMMA/(4*fields(1,0.)['q'])
    with Path(__file__).with_suffix('.csv').open('w',newline='') as dst:
        w=csv.writer(dst,lineterminator='\n')
        w.writerow('epsilon density start truth clean err8 err6 err4'.split())
        w.writerows([[f'{x:.12g}' for x in row] for row in rows])


if __name__=='__main__':
    main()
