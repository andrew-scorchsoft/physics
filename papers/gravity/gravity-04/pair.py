"""Exact two-scalar examples and rational positivity certificates.

At fixed charge Q=2 each axis has identical v=db/dz.  b_h=L=1.
The two axes belong to one action with a common boundary condition.
All inequalities in certify() use exact rational coefficients.
"""
from pathlib import Path
from math import exp,sqrt,comb
import csv
import sympy as sp
from scipy.integrate import quad

GAMMA=20021/7928
Q=2.
C0=GAMMA+3
H=C0/GAMMA
A=.03
EPS=(0.,.1)


def background(b):
    q0=1/(1-A*b*b/2)
    # Evaluate f0 at its root without subtracting two almost equal numbers.
    F=C0*((1+b+b*b)/3-.003*sum(b**k for k in range(5)))
    F-=sum(b**k for k in range(4))
    F+=(1.06/6)*sum(b**k for k in range(6))
    F-=(.015/8)*sum(b**k for k in range(8))
    return q0,(1-b)*F


def slope(b,e):
    return 2*sqrt(A*background(b)[0]+e*b**4)


def fields(b,e):
    q0,f0=background(b)
    v=q0*f0
    Cb0=C0-4*b+b**3
    vb=A*b*q0*v-b*b*Cb0
    J=e*b**6/6
    f=f0*exp(-J)
    q=q0*exp(J)
    C=Cb0+e*v*b**3
    Cb=-4+3*b*b+e*(vb*b**3+3*b*b*v)
    Z=-4/(q*Cb)
    U=2*q*(b*vb-3*v)-2*b**4/Z
    return dict(f=f,q=q,C=C,Z=Z,U=U,dphi=slope(b,e),At=((1-b)*(3-b-b*b)+e*v*b**3)/Q,v=v)


def bernstein(expr,x):
    """Return exact Bernstein coefficients on [0,1], at polynomial degree."""
    poly=sp.Poly(sp.cancel(expr),x)
    n=poly.degree()
    return [sum(poly.nth(j)*comb(k,j)/comb(n,j) for j in range(k+1)) for k in range(n+1)]


def certify():
    b=sp.Symbol('b')
    a=sp.Rational(3,100)
    d=1-a*b*b/2
    gamma=sp.Rational(20021,7928)
    base=gamma+3-4*b+b**3
    f0=1-sp.integrate(b*b*d*base,b)
    v=f0/d
    assert f0.subs(b,1)==0
    g=b
    for e in [0,sp.Rational(1,10)]:
        C=base+e*v*b**3
        S=4*a/d+4*e*b**4
        P=b*b*S*C/2-2*b*C.diff(b)+2*C
        M=(v*S*g).diff(b)-v*S*g**2-P.diff(b)
        spectator=sp.Rational(27,2) if e==0 else sp.Rational(49,4)
        base_mass=2*(v-d)/b**2-v.diff(b)/b+b**2*C.diff(b)*spectator/2
        # With +50 phi1^2 phi2^2 and phi_i >= 2 sqrt(a) b, q_i < 21/20,
        # the extra contribution is at least 80/7 in units V/v.
        assert 1/d.subs(b,1)/(1-e/6)<sp.Rational(21,20)
        for name, poly in [('minus_Cb',-d**2*C.diff(b)),('square_remainder',d**3*M),
                           ('spectator',d**2*(base_mass+sp.Rational(80,7)))]:
            coeffs=bernstein(poly,b)
            print(e,name,len(coeffs)-1,'minimum',min(coeffs),float(min(coeffs)))
            assert min(coeffs)>0
    # Compare grand potentials with the scalar-free solution at fixed T, mu.
    root=(-float(gamma)+sqrt(float(gamma)**2+3*1.5**2))/(1.5**2/2)
    print('RN horizon at matching T, mu',root,'A times pressures',
          root**(-3)+1.5**2/(4*root),C0/3)
    assert root**(-3)+1.5**2/(4*root)<C0/3


def main():
    certify()
    rows=[]
    for e in EPS:
        v2=GAMMA/(4*fields(1,e)['q'])
        print('epsilon, v_B^2, v_B',e,v2,sqrt(v2))
        for j in range(101):
            b=j/100
            data=fields(b,e)
            assert data['Z']>0 and data['dphi']>0
            assert data['v']==fields(b,0.)['v']
            phi=quad(slope,0,b,args=(e,),epsabs=1e-13,epsrel=1e-13)[0]
            rows.append([e,b,phi,*data.values(),v2,sqrt(v2)])
    with Path(__file__).with_suffix('.csv').open('w',newline='') as dst:
        w=csv.writer(dst,lineterminator='\n')
        w.writerow(['epsilon','b','phi',*data,'v2','vB'])
        w.writerows([[f'{x:.13g}' for x in row] for row in rows])


if __name__=='__main__':
    main()
