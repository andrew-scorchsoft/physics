"""No-derivative finite-window upper limits on the butterfly speed.

Use a 3+1 dimensional, radial-scalar background b'=q f, q=1+b²/2,
b_h=1. The forward problem only supplies two r values at a time. The
inverse uses lambda, the interval length and the r values. No horizon
slope or radial samples enter the estimator. All inputs are synthetic.
"""
from pathlib import Path
import csv
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq


def G(r):
    """Closed antiderivative via h=(1-exp(-r))^(1/3)."""
    assert r >= 0
    t = np.cbrt(-np.expm1(-r))
    # -log(1-t) = r + log(1+t+t²); avoids cancellation for large r.
    return r+1.5*np.log1p(t+t*t)+np.sqrt(3)*np.arctan2(np.sqrt(3)*t,2+t)


def upper_length(r1,r2,lam,m):
    """Maximum allowed change in u using only this interval and the slopes."""
    assert 0 < lam <= 1 and m>=1 and 0<=r1<r2
    if m==1:return G(r2)-G(r1)
    if lam==1:return G(r2)-G(r1)
    cross=np.log1p((m-1)/(1-lam))
    s=np.clip(cross,r1,r2)
    res=(G(s)-G(r1))/lam**(2/3)
    if s<r2:
        res+=G(r2-np.log(m))-G(max(0.,s-np.log(m)))
    return res


def bound(r1,r2,du,lam):
    """An interval-level bound, not a whole-data consistency test."""
    if du <= G(r2)-G(r1):
        return .75
    upper=1+(1-lam)*np.expm1(r2)
    gap=lambda m: upper_length(r1,r2,lam,m)-du
    if gap(upper)<-1e-11:raise ValueError('lower NEC envelope breached')
    root=brentq(gap,1.,upper,xtol=1e-13)
    return .75/root


def forward():
    lam=6*(1-np.sqrt(2.)*np.arctan(1/np.sqrt(2.)))
    gamma=3/lam
    # Evolve r and b in u=gamma Z to avoid evaluating a vanishing f by subtraction.
    def fun(u,state):
        b,r=state
        return [(1+b*b/2)*np.exp(-r)/gamma,b*b]
    sol=solve_ivp(fun,[0.,20.],[0.,0.],method='DOP853',max_step=.04,
                  dense_output=True,atol=1e-15,rtol=5e-14)
    assert sol.success
    return sol.sol,lam,.75/(lam*1.5)


def main():
    sol,lam,v2=forward()
    grid=np.linspace(.001,19,800)
    V=np.array([G(r) for r in sol(grid)[1]])
    grad=np.diff(V)/np.diff(grid)
    assert min(grad) >= lam**(2/3)-1e-9 and max(grad)<1+1e-9
    assert np.min(np.diff(grad))>-1e-10
    assert np.allclose([G(y) for y in [.01,.1,1.,10.]],
                       [quad(lambda a:3/(1-a**3),0,np.cbrt(-np.expm1(-y)))[0]
                        for y in [.01,.1,1.,10.]],rtol=1e-10)
    rows=[]
    for u in [.5,1.,2.,3.,4.,5.,6.,7.,8.,9.,10.,11.,12.,13.,14.,15.,16.,17.,18.]:
        du=1.
        r1,r2=sol([u,u+du])[1]
        mtrue=.75/v2
        assert G(r2)-G(r1)<=du+1e-11
        assert du<=upper_length(r1,r2,lam,mtrue)+1e-11
        exact=bound(r1,r2,du,lam)
        # Bounds in the worst direction for |delta r_i| <= eps, on exact centres.
        caps=[bound(max(0,r1-eps),r2+eps,du,lam) for eps in (1e-8,1e-6,1e-4)]
        assert v2-1e-8 <= exact <= caps[0]+1e-12
        assert min(np.diff(caps))>=-1e-11
        rows.append([u,r1,r2,du,lam,v2,exact,*caps])
    assert abs(rows[-1][6]-v2)<1.e-5
    out=Path(__file__).with_suffix('.csv')
    with out.open('w',newline='') as dst:
        w=csv.writer(dst,lineterminator='\n')
        w.writerow('u r1 r2 du lambda v2 clean eps8 eps6 eps4'.split())
        w.writerows([[f'{x:.13g}' for x in row] for row in rows])
    print('v_B²',v2,'clean final',rows[-1][6])
    print('best window starts and caps',[(rows[np.argmin([r[j] for r in rows])][0],
         min(r[j] for r in rows)) for j in [7,8,9]])


if __name__=='__main__':
    main()
