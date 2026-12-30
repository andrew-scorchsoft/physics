"""Check of the energy identity behind the converse (EXTEND.md, Theorem 2), two centres, by 2D quadrature in prolate coordinates:
  2 pi z^T Mcal z = int [ S_ij dz^i.dz^j - 2 omega.(dz^1 x dz^2) ] + int |d chi_-|^2 ,  z(p) = (H_+)^{-1} (sum psi_b/r_b)_+ .
Holds for good AND bad solutions as long as H_+ is invertible.  Derivatives by complex step.  Q (positive 2-plane) is random."""
import numpy as np,sys
from core import *
from horizons import bps,E8
_e,_U=np.linalg.eigh(_t:=np.array([[0,0,0,-.5],[0,0,.5,0],[0,.5,0,0],[-.5,0,0,0]]))
B0=(_U/np.sqrt(np.abs(_e)))[:, np.argsort(-_e)]      # columns: 2 positive then 2 negative, (.,.)=diag(+,+,-,-)
def boost(rng,s=.4):
    from scipy.linalg import expm
    K=np.zeros((4,4)); K[:2,2:]=rng.normal(size=(2,2))*s; K+=K.T; return B0@expm(K)
def run(rng,kind,N):
    G=[bps(rng,.5) if k=='b' else d6(rng.choice([-2.,-1,1,2]),rng.normal(size=3)) for k in kind]; R=1.; X=np.array([[0,0,-.5],[0,0,.5]])*R
    A=np.array([[symp(g,e) for e in E8] for g in G]); g12=symp(*G)/R; h0=np.linalg.lstsq(A,-np.array([g12,-g12]),rcond=None)[0]; ker=np.linalg.svd(A)[2][2:]
    for _ in range(2000):
        h=(h0+ker.T@rng.normal(size=len(ker))*10**rng.uniform(-.5,1)).reshape(2,2,2)
        if all(np.linalg.eigvalsh(T(h,h,f)).min()>0 for f in range(3)): break
    else: return None
    M=Mcal(G,h,X); V=boost(rng); iV=np.linalg.inv(V); g=[iV@a.reshape(4,2) for a in G]; hh=iV@h.reshape(4,2); eta=np.array([1,1,-1,-1.])
    z=rng.normal(size=(2,2)); psi=[g[a]@z[a] for a in (0,1)]
    # nodes: xi=1+s^2-type map, eta in [-1,1]
    x,w=np.polynomial.legendre.leggauss(N); e=x; we=w; u=(x+1)/2; xi=1+(u/(1-u))**2; wx=w/2*2*u/(1-u)**3
    XI,ET=np.meshgrid(xi,e,indexing='ij'); W=np.outer(wx,we); a=R/2
    rho=a*np.sqrt((XI**2-1)*(1-ET**2)); zz=a*XI*ET; vol=2*np.pi*a**3*(XI**2-ET**2)
    def f(rho,zz):
        r1=np.sqrt(rho**2+(zz+a)**2); r2=np.sqrt(rho**2+(zz-a)**2)
        H=hh[...,None,None]+g[0][...,None,None]/r1+g[1][...,None,None]/r2; P=psi[0][:,None,None]/r1+psi[1][:,None,None]/r2
        d=H[0,0]*H[1,1]-H[0,1]*H[1,0]; Z=np.array([(P[0]*H[1,1]-P[1]*H[0,1])/d,(H[0,0]*P[1]-H[1,0]*P[0])/d]); chi=np.einsum('aijk,ijk->ajk',H,Z)-P
        return H,Z,chi,d,r1,r2
    ep=1e-30; H,Z,c,d,r1,r2=f(rho,zz)
    if d.min()<=0<=d.max(): return None
    _,Zr,cr,*_=f(rho+1j*ep,zz+0j); _,Zz,cz,*_=f(rho+0j,zz+1j*ep); Zr,Zz,cr,cz=[q.imag/ep for q in (Zr,Zz,cr,cz)]
    S=np.einsum('a,aijk,aljk->iljk',eta,H,H)
    E=np.einsum('iljk,ijk,ljk->jk',S,Zr,Zr)+np.einsum('iljk,ijk,ljk->jk',S,Zz,Zz)
    # omega_phi (orthonormal) from the pair formula; (p-x1)x(p-x2) = rho*R in the phi direction (+/-)
    # p-x1=(rho,z+a), p-x2=(rho,z-a): cross = phihat*[(z+a)rho-rho(z-a)] = phihat*R*rho  (phihat = zhat x rhohat)
    om=symp(*G)*R*rho/(r1*r2*R*(r1+r2+R)); cr12=Zz[0]*Zr[1]-Zr[0]*Zz[1]     # (dz1 x dz2).phihat
    t1=(W*vol*E).sum(); t2=(W*vol*om*cr12).sum()*2; t3=(W*vol*(cr[2:]**2+cz[2:]**2+0*cr[2:]).sum(0)).sum(); plus=np.abs(c[:2]).max()
    lhs=2*np.pi*z.ravel()@M@z.ravel(); return lhs,t1,t2,t3,plus,np.linalg.eigvalsh(M).min()
if __name__=="__main__":
    for kind in ('bb','bd','dd'):
        rng=np.random.default_rng(3); k=0; print(kind,"   lhs      | (S+chi) , omega part | rel. resid. with -omega / +omega, N=80 and 160")
        while k<6:
            st=rng.bit_generator.state; a=run(rng,kind,80)
            if a is None: continue
            rng.bit_generator.state=st; b=run(rng,kind,160); k+=1
            f=lambda q,s:(q[1]+q[3]+s*q[2])/q[0]-1
            print("  %11.5f | %10.4f %10.4f | %9.1e %9.1e / %9.1e  eigmin %.3g"%(b[0],b[1]+b[3],b[2],f(a,-1),f(b,-1),f(b,1),b[5]))
