"""A family with a common homogeneous shear spectrum and different horizons.

L=b_h=1, Q^2=3, two-derivative Einstein-Maxwell-scalar normalisation
R-(grad phi)^2/2-U(phi)-Z(phi)F^2/4. Only the interval from the boundary
to the horizon is used. Fields of distinct family members differ beyond
b=1/2, with separate couplings on two axes of one theory (see paper).
"""
import csv
from pathlib import Path
from math import sqrt, exp
import numpy as np
from scipy.integrate import quad

GAMMA=35/9
Q=sqrt(3.)
BUMP=True
DELTAS=(1.,.1,.01,.001,.0001,.00001,.000001)


def background(b):
    q0=1/(1+b*b*(-.5+b-b*b))
    F=(1-b)*(1+b+b*b+b**3*(-8/27+b*(-8/27+b*(5/54-5*b/9))))
    return q0,F


def dq0(b):
    return b*(1-3*b+4*b*b)*background(b)[0]**2


def switch(b):
    if not BUMP:return b**3,3*b*b
    if b<=.5:return 0.,0.
    t=2*b-1
    W=exp(1-1/t)
    return W,2*W/t**2


def profile(b,delta):
    W,Wp=switch(b)
    den=1-b+delta*W
    val=exp(-b-.5*b*b)*(1-b)/den
    return val,-(1+b)*val-exp(-b-.5*b*b)*delta*(W+(1-b)*Wp)/den**2


def kernel(b,delta):
    if b==1.:return 3*exp(-1.5)/(GAMMA*delta)
    q0,f0=background(b)
    return 3*b*b*profile(b,delta)[0]/(q0*f0)


def integrated(b,delta):
    # A logarithmic subdivision resolves the shrinking final layer.
    points=[p for p in [.5]+[1.-10.**(-n) for n in range(1,9)] if p<b]
    return quad(kernel,0,b,args=(delta,),epsabs=2e-12,epsrel=2e-12,
                points=points,limit=250)[0]


def phi_slope(b,delta):
    q0,F=background(b)
    return 2*sqrt((1-3*b+4*b*b)*q0+(kernel(b,delta)/b if b else 0.))


def fields(b,delta):
    q0,F=background(b)
    h,hb=profile(b,delta)
    J=integrated(b,delta)
    q=q0*exp(J)
    f=F*exp(-J)
    C=GAMMA+3*h
    Z=-1/(hb*q)
    v=q0*F
    vb=dq0(b)*F-GAMMA*b*b
    U=2*q*(b*vb-3*v)-3*b**4/(2*Z)
    return dict(f=f,q=q,C=C,Z=Z,U=U,dphi=phi_slope(b,delta),At=Q*h,v=v)


def main():
    rows=[]
    for d in DELTAS:
        hor=fields(1.,d)
        v2=GAMMA/(4*hor['q'])
        # Check the electrostatic potential drop using direct radial quadrature.
        pts=[.5]+[1.-10.**(-n) for n in range(1,9)]
        drop=quad(lambda b:-Q*profile(b,d)[1],0.,1.,points=pts,
                  epsabs=1e-10,epsrel=1e-10)[0]
        assert abs(drop-Q)<1e-9
        for b in (0.,.25,.5,.65,.8,.95,.99,1.):
            fields_b=fields(b,d)
            assert fields_b['Z']>0 and fields_b['dphi']>0
            if BUMP and b<=.5:assert fields_b==fields(b,1.)
            phi=quad(phi_slope,0,b,args=(d,),points=[x for x in pts if x<b],
                     epsabs=1e-11,epsrel=1e-11)[0]
            rows.append([d,b,phi,*fields_b.values(),hor['q'],v2,sqrt(v2),
                         hor['U'],hor['Z'],drop])
        print('delta, vB, horizon kinetic coefficient, potential',
              d,sqrt(v2),hor['Z'],hor['U'])
    with Path(__file__).with_suffix('.csv').open('w',newline='') as dst:
        w=csv.writer(dst,lineterminator='\n')
        w.writerow(['delta','b','phi',*fields_b,'q_h','v2','vB','U_h','Z_h','mu'])
        w.writerows([[f'{z:.13g}' for z in row] for row in rows])


if __name__=='__main__':
    main()
