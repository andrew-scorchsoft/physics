"""Joint (scalar + charge) quadratic form, C_h=1, beta-free:
 Q/n = int z^2 d(-Sig) + 2 int u c z'^2 dtau - 2 mu int z du + mu^2 [xi/(1+xi)+w_h-u_h],  Sig=c(k+u+w)
 nonneg for all (z,mu)  <=> E>=0 on fixed (s,rho) and eps(s,rho) locally convex.
 prediction: min_z Q/n at mu=1 = n (dxi/dlog y - xi)/(1+xi),  y=rho/s."""
import numpy as np
from scipy.linalg import solveh_banded, eigvalsh_tridiagonal
def form(l,u,w,n,H,um=None,wm=None):
    """l nodes (b_h=1 -> l[-1]=0), u,w at nodes; returns tridiag (diag,off), lin, const, delta, H check"""
    k=n-1;d=n+1;h=np.diff(l)
    um=(u[1:]+u[:-1])/2 if um is None else um; wm=(w[1:]+w[:-1])/2 if wm is None else wm
    lc=np.r_[np.cumsum((wm*h)[::-1])[::-1],0]; c=np.exp(lc)      # log c(l)=int_l^0 w ; H=c(-inf)
    g=um+wm; lR=np.r_[-np.cumsum(((d-g)*h)[::-1])[::-1],0]        # log R/R_h
    R=np.exp(lR); dR=np.diff(lR); seg=np.where(abs(dR)>1e-9,np.diff(R)/np.where(abs(dR)>1e-9,dR,1),(R[1:]+R[:-1])/2)*h
    tail=R[0]/d; tot=tail+seg.sum(); delta=1/tot
    y=np.r_[np.cumsum(seg[::-1])[::-1],0]*delta                   # y=f=1-x
    # J=R delta/f ; int dl/ (1/J): element stiffness = 2 uc / (int J dl)/... use dtau=log(f_i/f_{i+1})
    with np.errstate(divide='ignore'): dt=-np.log1p(-seg*delta/y[:-1]*(1-1e-15)); dt[-1]=np.inf
    cm=np.sqrt(c[1:]*c[:-1]); kp=np.minimum(2*um*cm/dt,1e8)
    Sig=c*(k+u+w); Sm=(Sig[1:]+Sig[:-1])/2; m=(u[1:]+u[:-1])/2
    a=np.r_[H*k-Sm[0],Sm[:-1]-Sm[1:],Sm[-1]-Sig[-1]]; ln=np.r_[m[0],np.diff(m),u[-1]-m[-1]]
    D=a+np.r_[0,kp]+np.r_[kp,0]
    xi=H-1
    return D,-kp,ln,xi/(1+xi)+w[-1]-u[-1],delta,c[0]
def minform(l,u,w,n,H,**k):
    D,o,ln,M,delta,c0=form(l,u,w,n,H,**k)
    e0=eigvalsh_tridiagonal(D,o,select='i',select_range=(0,1))
    z=solveh_banded(np.vstack([np.r_[0,o],D+1e-9]),ln) if e0[0]>-5e-10 else None
    return e0,(M-ln@z if z is not None else None),delta,c0,z
if __name__=='__main__':
    n=2
    for xi in(.3,1,3):   # Gubser-Rocha r0=1,Q=xi
        r=np.r_[1+np.expm1(np.linspace(np.log(1e6),0,40001))];Q=xi
        lb=-(np.log(r)/4+.75*np.log(r+Q));l=lb-lb[-1]
        lb_r=-(1/(4*r)+.75/(r+Q)); lphi=(1/(1+Q/r))*(-Q/r**2)/2/lb_r   # d vphi/dl
        u=3*lphi**2/4      # canonical |phi_l|^2=3 vphi_l^2, u=/(2n)
        # c: C=-(f_z)/b^2, f=1-m/(Q+r)^3 -> C = r^? compute  C= f_r*r_z.. = 3 m e^{4A}/(Q+r)^4 ->3 (Q+1)^3 r/(Q+r)
        C=3*(Q+1)**3*r/(Q+r); c=C/C[-1]; w=-(1/r-1/(Q+r))/lb_r; 
        e0,m,delta,c0,z=minform(l,u,w,n,1+xi)
        print('GR',xi,'c0',c0,'vB2',delta/4,3/(4+xi),'eig',e0,'min',m,'pred',n*xi/(1+xi))
