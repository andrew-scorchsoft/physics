"""Independent tests of the necessary inequalities. No data files required.

The charged models are RN (several dimensions), AdS4 Gubser-Rocha
(Chagnet et al., 2209.13951, marginal case) and the synthetic examples
of Gravity 04. Only these last two use numerical quadrature for J.
"""
from pathlib import Path
import csv
import numpy as np
import sympy as sp
from scipy.integrate import quad

def analytic():
    p,a=sp.symbols("p a",positive=True)
    b=p/a/(1-p)**sp.Rational(1,4)
    phi=-sp.sqrt(3)/2*sp.log(1-p)
    e=sp.simplify(b*phi.diff(p)/b.diff(p))
    c=(1+a)*(1-p)
    g=e**2/4-b*c.diff(p)/b.diff(p)/c
    assert sp.simplify(c*(1+g)-(1+a)*(1-p**2/(4-3*p)**2))==0
    x=((1+a)*p/a)**3
    assert sp.simplify(sp.integrate(c*x.diff(p),(p,0,a/(1+a)))-1-a/4)==0
    # Verify the full single-scalar equation acting on e using U and K.
    Q2=3*a*(1+a)**3
    K=sp.sqrt(1-p)
    f=1-x
    q=(4-3*p)/(4*(1-p)**sp.Rational(3,4))
    v=q*f
    Ch=3*(1+a)**2
    def db(y):return sp.factor(y.diff(p)/b.diff(p))
    def dphi(y):return sp.factor(y.diff(p)/phi.diff(p))
    Upp=-((1-p)**sp.Rational(-1,2)+(1-p)**sp.Rational(1,2))
    Xpp=Upp+Q2*b**4*K/6
    r=v/b**3
    assert sp.simplify(db(f)+Ch*c*b**2/q)==0
    assert sp.simplify(db(c)*Ch+Q2*K/q)==0
    assert sp.simplify(db(q)/q-e**2/(4*b))==0
    assert sp.simplify(dphi(dphi(K))-K/3)==0
    Le=-db(b*r*db(e))+(Xpp/(q*b**4)-db(r*e**2/2))*e
    assert sp.simplify(sp.factor(e*Le+2*Ch*db(c*(1+g))))==0
    # Thermodynamic charge-difference Hessian, cf. arXiv:2411.09454 (3.2).
    z,B,q=sp.symbols('z B q',positive=True)
    E=B**(-sp.Rational(1,2))*((B*B+(q+z)**2)*(B*B+(q-z)**2)*(B*B+q*q)*B*B)**sp.Rational(1,4)
    mode=(E.diff(z,2)/2).subs(z,0).subs(q,sp.sqrt(a)*B).subs(B,(1+a)**sp.Rational(3,2))
    assert sp.simplify(mode-(1-a)/(2*(1+a)**2))==0
    from scipy.optimize import brentq
    alpha=2/3
    P=brentq(lambda p: (p-1-np.log(p))/(p-1/p)-alpha,1.001,100.)
    result=.75*np.exp(-(P-1-np.log(P))/2)*(1-alpha*(1+1/P))
    assert .00844<result<.00845
    print('No area calibration, n=2, H=3',P,result)
    print('Gubser-Rocha Hessian, background and monotonic factor checked')

def bounds(n,H,lam):
    d=n+1
    D=.5+np.log(H/lam)
    k=max(0,2*(n-1)*(H-1)/d-1)
    floor=4*d*np.exp(-3-k*D)/D
    P=np.linspace(1,200,19901)
    L=(P-1-np.log(P))/2
    B=(P+2+1/P)/2
    trial=np.exp(-L)*(d*(L+np.expm1(-L))**2/D+d*(L+1)-B*(n-1)*(H-1))
    return floor, max(trial)

def test(label,n,H,lam,J,delta,U):
    d=n+1
    simple=(3*n-1)*max(1,lam)-2*(n-1)*H
    strong=(3*n-1)*J-2*(n-1)*H
    explicit,refined=bounds(n,H,lam)
    assert min(H, H/lam, J, J/lam)>=1-1.e-12
    assert explicit>0
    assert max(explicit,refined,simple,strong)<delta+1e-10
    assert delta<=min(U,d,d/lam)+1e-10
    if label.startswith('RN'):
        assert abs(strong-delta)<1e-11 and abs(U-delta)<1e-11
    return [label,n,H,lam,J,*[z/(2*n) for z in [simple,strong,explicit,refined,delta,U]]]

def examples():
    rows=[]
    for n in [2,3,4,7,13]:
        d=n+1
        for frac in [.05,.5,.9]:
            a=frac*d/(n-1)
            gamma=d-(n-1)*a
            C0=d*(1+a)
            J=(C0**2/d-2*C0*a+4*n*n*a*a/(3*n-1))/gamma
            rows.append(test('RN-'+str(frac),n,C0/gamma,d/gamma,J,gamma,gamma))
    for a in [.01,.1,1,3,5,10,25]:
        rows.append(test('GR-'+str(a),2,1+a,(1+a)**.25,1+a/4,12/(4+a),3))
    for eps in [0.,.1]:
        gamma=20021/7928
        H=(gamma+3)/gamma
        def fields(b):
            g=gamma+3
            f0=1-g*(b**3/3-.003*b**5)+b**4-1.06*b**6/6+.015*b**8/8
            q=np.exp(eps*b**6/6)/(1-.015*b*b)
            C=g-4*b+b**3+eps*f0*b**3/(1-.015*b*b)
            return q,C
        def integrand(b):
            q,C=fields(b)
            return b*b*C*C/(q*gamma)
        J=quad(integrand,0.,1.,epsabs=1e-13)[0]
        qh=fields(1.)[0]
        Zh=4/((1+eps*gamma)*qh)
        rows.append(test('pair-'+str(eps),2,H,3/gamma,J,gamma/qh,gamma*.75*Zh))
    return rows

if __name__=='__main__':
    analytic()
    rows=examples()
    with Path(__file__).with_suffix('.csv').open('w',newline='') as fh:
        w=csv.writer(fh,lineterminator='\n')
        w.writerow('model n H lambda J thermal strong explicit refined speed_squared dc_upper'.split())
        for row in rows:
            w.writerow(row[:2]+[f'{v:.13g}' for v in row[2:]])
    print('Tests passed:',len(rows))
