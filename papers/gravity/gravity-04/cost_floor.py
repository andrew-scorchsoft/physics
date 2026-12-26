"""Combine Gravity 04's upper enclosure with Gravity 05's stability bound.
The costs used here are synthetic static quadratures with exact thermal scales.
"""
from pathlib import Path
from scipy.integrate import quad
import csv
import numpy as np
from cap import solve,estimate
from response import enclose
from pair import EPS,GAMMA,H,fields

def lower(r,t,err):
    _,fu,_,Bu=enclose(r[1:],t[1:],err,err,raw=True)
    # On each bin use the least c-1. Summation by parts permits the
    # cumulative x=1-f to be replaced at every node by its lower endpoint.
    coef=np.maximum(0,H/Bu-1)
    assert np.max(np.diff(coef))<=0
    j=1+np.dot(coef,np.diff(np.r_[0.,1-fu]))
    return (5*max(1.,3/GAMMA,j)-2*H)/4,j

def main():
    rows=[]
    for e in EPS:
        s=solve(e)
        truth=GAMMA/(4*fields(1.,e)['q'])
        def integrand(b):
            y=fields(b,e)
            return y['C']**2*b*b/(GAMMA*y['q'])
        J=quad(integrand,0.,1.,epsabs=1.e-13)[0]
        exact=(5*J-2*H)/4
        for density in [100,400,1600]:
            _,r,p=s(np.arange(6*density+1)/density)
            t=p/(1+p)
            for err in (0.,1e-8,1e-6,1e-4):
                lo,j=lower(r,t,err)
                hi=min(estimate(r,t,density,err))
                assert lo<exact<truth<hi
                row=(e,density,err,J,j,exact,lo,truth,hi)
                if density==400 and err==1.e-6:print(*row)
                rows.append(row)
    with Path(__file__).with_suffix('.csv').open('w',newline='') as out:
        wr=csv.writer(out,lineterminator='\n')
        wr.writerow('epsilon density err integral integral_lower exact_floor sampled_floor truth upper'.split())
        wr.writerows([[f'{v:.12g}' for v in row] for row in rows])

if __name__=='__main__':
    main()
