"""k=2 -> 1+1 factorisation of the full D(-1)/D3 measure, all constants, C_{D^2}=1.
R(r) = [k=2 measure, off-diagonals integrated at quadratic order] / [1/2 (k=1 measure)^2]. Expect R->1."""
import numpy as np
from math import pi
from model import *
def VolU(k): 
    from math import factorial
    v=(2*pi)**(k*(k+1)/2)
    for j in range(k): v/=factorial(j)
    return v
def ck(k): return 2.**(-3*k*k-6*k)*pi**(-4.5*k*k-2*k)/VolU(k)   # |phase| ; phase i^{k^2}/(...) treated analytically
rng=np.random.default_rng(11)
m=Model(2,cenA=False);m1=Model(1,cenA=False)
T=m.T; # order: 1/sqrt2, T3, T1, T2
def lin(X): return np.array([np.trace(X@t).real for t in T])
def put(chi,a,w):
    x=np.zeros(m.nb)
    for i in range(6): x[m.oC+4*i:m.oC+4*i+4]=lin(np.diag(chi[:,i]))
    for i in range(4): x[4*i:4*i+4]=lin(np.diag(a[:,i]))
    for ad in range(2):
        for i in range(2): x[m.oW+(2*ad+i)*2]=w[i,ad].real;x[m.oW+(2*ad+i)*2+1]=w[i,ad].imag
    return x
def ratio(chi,a,w,n):  # separation direction n is a coordinate axis (a-direction 0..3 or chi-direction 4..9)
    x=put(chi,a,w)
    base=(4*n if n<4 else m.oC+4*(n-4))
    gauge=[base+2,base+3]; rho=x[base+1]
    off=[4*i+j for i in range(4) for j in(2,3)]+[m.oC+4*i+j for i in range(6) for j in(2,3)]
    y=[o for o in off if o not in gauge]
    Qx=np.einsum('qij,j->qi',m.Q,x);q=Qx@x
    g=(4*m.c*q)@Qx; H=np.einsum('q,qi,qj->ij',8*m.c,Qx,Qx)+np.einsum('q,qij->ij',4*m.c*q,m.Q)
    b=g[y];H=H[np.ix_(y,y)]
    lnG=0.5*len(y)*np.log(2*pi)-0.5*np.linalg.slogdet(H)[1]+0.5*b@np.linalg.solve(H,b)
    S0=(q**2)@m.c
    S12=0;W=1
    for i in range(2):
        W0=(abs(w[i])**2).sum();S12+=(chi[i]**2).sum()*W0+W0**2/16;W*=W0**4
    F=np.einsum('i,ijk',x,m.M)
    # drop Cartan theta (generators 0,1) = the 2x8 exact zero modes
    nl=8*m.nC; drop=[nl+s*4+b for s in range(8) for b in(0,1)]
    keep=[i for i in range(m.nf) if i not in drop]
    P=pf(F[np.ix_(keep,keep)])
    # reference orientation: product of k=1 Pfaffians in the same variable order
    lead=ck(2)/ck(1)**2*4*pi*rho**2
    return lead*np.exp(lnG-S0+S12)*P/W
chi=rng.normal(size=(2,6))*.8;a0=rng.normal(size=(2,4))*.5;w=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
print('c_2/c_1^2=',ck(2)/ck(1)**2,' (2^-7 pi^-10 =',2**-7*pi**-10,')')
print('separate along D3 direction a_1, generic w,chi')
for r in(4,8,16,32,64,128):
    a=a0.copy();a[0,0]=-r/2;a[1,0]=r/2; R=ratio(chi,a,w,0);print(r,np.round(R,8),' (R-1) r^2=',np.round((R-1)*r*r,3))
print('separate along chi_1 with instanton 2 far from the D3 and w_2 ~ 1/|chi|')
for r in(4,8,16,32,64):
    c=chi.copy();c[1,0]=r;c[0,0]=.3;w_=w.copy();w_[1]=w[1]/r; R=ratio(c,a0,w_,4);print(r,np.round(R,8),' (R-1) r^2=',np.round((R-1)*r*r,3))
print('wrong Yukawa phase as literally printed (-2i Sigma mubar mu chi):')
m=Model(2,cenA=False,y4=1)
for r in(4,32,128):
    a=a0.copy();a[0,0]=-r/2;a[1,0]=r/2;print(r,np.round(ratio(chi,a,w,0),8))
