#!/usr/bin/env python3
"""Actual b-less retained NS parent pairing with the relative-projection correction.
Common stripped source/CP/BPZ phase, sign of upper homotopy globally transported.
K_v = integral Ξ b_q Φ for actual pure upper collar. H=X0 b0 K_v/L0.
"""
import sympy as S
import numpy as np
from numpy.polynomial.legendre import leggauss
import sys
# Exact pure node maps and factorized split +2 parent ghost determinant, mu at infinity.
al,w=S.symbols('alpha w',positive=True)
f1=2*w/(2*al+w);f3=(w-2*al)/(2*w);G=lambda z:-1/(2*al*(z-1)/(z+1))
for sg,ff in ((1,f1),(-1,f3)):
    assert S.simplify(G(ff)-(sg/(2*al)+w/al**2/(1-sg*w/(2*al))))==0
x,y,z,u,a,b,A=S.symbols('x y z u a b A'); r=S.symbols('r')
Cmat=S.Matrix([[1/a,1/a**2,1/(a-b),1/(a-r)],[1,0,1,1],[0,1,b,r],[0,0,b*b,r*r]])
C=S.factor(S.limit(Cmat.det()/r**2,r,S.oo));assert C==b*b/(a*a*(a-b))
E0=(1/(A-u)-1/(A-y))/y**2-(-1/u+1/y)/(A-y)**2
E=S.factor(E0.subs(A,a));assert S.cancel(E-a*(u-y)**2/(u*y*y*(a-u)*(a-y)**2))==0
P=(a-x)**2*(a-z)*(a-y)**4
H=S.factor(-((S.diff(C*P,a)*E0+2*C*P*S.diff(E0,A)).subs(A,a))/4)
Hf=-C*P*E*(-1/(a-b)+2/(a-x)+1/(a-z)-2/(a-u))/4
assert S.cancel(H-Hf)==0
print('exact parent cubic bc, eta-xi double cancellation and split derivative factorization PASS')
# Ordered exterior parity: Ξ c_b J Y_d O in source b0 K_v, external D first, mu last.
seq=['c0','cp0','e0','Xi','cb','J','ey','cr','R','eA','ba'];dst=['ba','c0','cp0','cb','cr','e0','eA','ey','Xi','J','R'];ix=[dst.index(k) for k in seq]
assert sum(ix[i]>ix[j] for i in range(len(ix)) for j in range(i+1,len(ix)))==22
# scaling of weight-one J,Yd,O and one c(-1) leaves lambda^2.
assert 1+1+1-1==2
# Numerical parent integrals; normalizations g_s,disk and overall raw spin phase omitted.
RDT=np.longdouble;CDT=np.clongdouble

def gauss(lo,hi,n):
    t,w=leggauss(n);return np.asarray((lo+hi)/2+(hi-lo)/2*t,dtype=RDT),np.asarray((hi-lo)/2*w,dtype=RDT)
def runs(n=36,alpha=3,rho=1/6,qmin=0,lmin=0):
    q,qw=gauss(qmin,1,n);q=q[:,None];qw=qw[:,None]
    lam,lw=gauss(lmin,1,n);lam=lam[None,:];lw=lw[None,:]
    t=RDT(1)/(2*alpha);P=RDT(1)/alpha
    # Parent local A map f_A= T(r=0) f3 at puncture1.
    def f(h):return 1+P*h/(1-t*h)
    def der(h):return P/(1-t*h)**2
    out=0j
    for side in (1,-1):
        x0=-side*t;u0=side*t
        def g(w):return u0+w/alpha**2/(1-side*t*w)
        def dg(w):return 1/alpha**2/(1-side*t*w)**2
        # upper collar z,y and derivative dq, includes reflected half.
        z0=g(1j*rho*q);y0=g(-1j*rho*q);zd=1j*rho*dg(1j*rho*q);yd=-1j*rho*dg(-1j*rho*q)
        side_sum=0j
        for z1,y1,zp,yp,mirror in [(z0,y0,zd,yd,1),(y0,z0,yd,zd,-1)]:
            z=f(lam*z1);y=f(lam*y1);x=f(lam*x0);u=f(lam*u0);a=1
            # Differences evaluated analytically in f for stability as lambda,q→0.
            def diff(v,vp):return P*lam*(v-vp)/((1-t*lam*v)*(1-t*lam*vp))
            az=diff(0,z1);ay=diff(0,y1);ax=diff(0,x0);au=diff(0,u0);uy=diff(u0,y1)
            base=diff(x0,z1)*diff(x0,y1)**2*diff(z1,y1)
            # b0 K_v = Ξ [(y z'−z y') c_x − x z' c_y + x y' c_z] J Yd O.
            for b0,coeff in [(x0,y1*zp-z1*yp),(y1,-x0*zp),(z1,x0*yp)]:
                b=f(lam*b0);ab=diff(0,b0)
                cpe=b*b*ax*ax*az*ay*ay*uy*uy/(a*ab*u*y*y*au)
                raw=-cpe*(-1/ab+2/ax+1/az-2/au)/(4*base)
                weights=der(lam*z1)*der(lam*y1)*der(lam*x0)/der(lam*b0)
                side_sum+=np.sum(qw*lw*lam*weights*raw*coeff)*mirror
        print('side',side,'raw contact',complex(side_sum),flush=True);out+=side*side_sum
    print('total orientation-weighted parent H contact',complex(out),'n',n,'rho',rho,'qmin',qmin,'lmin',lmin,flush=True)
    return out
if __name__=='__main__':
    n=int(sys.argv[1]) if len(sys.argv)>1 else 36
    runs(n);runs(n, qmin=1e-4,lmin=1e-4)
