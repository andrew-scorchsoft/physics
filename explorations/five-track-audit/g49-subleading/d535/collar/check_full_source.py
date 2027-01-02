#!/usr/bin/env python3
"""Integrated upper source: seam collars + finite verticals + attached fill, against explicit outer states.
   S_up = residue - Q_B( K - K_v ),  i.e. sigma=-1 in  S_up = residue - Q_B(K + sigma K_v)."""
from collar_geom import *
import numpy as np
def gl(a,b_,n):
    x,w=np.polynomial.legendre.leggauss(n); return .5*(b_-a)*x+.5*(a+b_),.5*(b_-a)*w
def col(a): return np.asarray(a).reshape(-1,1)
n=40; qn,qw=gl(0,1,n)
def collar(T,qR,G,e,m):
    v,dv,y,dy,u,x=G.pts(e,m,col(qn)); return np.sum(col(qw)*with_op(T,pco(u),bPhi(v,dv,y,dy,x),qR))
def vertical(T,qR,G,e,m):        # int_{seam}^{y} dp dxi(p) Phi = -Xi Phi at q=1
    v,dv,y,dy,u,x=G.pts(e,m,1.); return -plain(T,mul(Xi(u,y),Phi(v,y,x)),qR)
def fill(T,qR,G,m):
    """attached one-form (1/4) b(V W), + collar end -> +-iR -> x jump -> - collar end; straight zeta lines"""
    tot=0; iR=1j*m*G.R
    zp=G.pts(1,m,1.); zm=G.pts(-1,m,1.)
    for a,b_,x in ((zp[0]-zp[5],iR,-G.t),(iR,zm[0]-zm[5],G.t)):
        s,w=gl(0,1,n); z=a+(b_-a)*s
        tot+=.25*np.sum(w*(b_-a)*plain(T,mul(J(z+x),W(x+0*z)),qR))
    x,w=gl(-G.t,G.t,n); z=x+iR
    tot+=.25*np.sum(w*(plain(T,mul(J(z),W(x+0j)),qR)+plain(T,mul(V(z),O(x+0j)),qR)))
    return tot
def S_up(T,qR,G,parts=False):
    C=Vt=F=0
    for m in (1,-1):                                   # mirror relative sign
        C+=m*(collar(T,qR,G,1,m)-collar(T,qR,G,-1,m))  # q:0->1 then 1->0
        Vt+=m*(vertical(T,qR,G,1,m)-vertical(T,qR,G,-1,m))
        F+=m*fill(T,qR,G,m)
    return (C,Vt,F) if parts else C+Vt+F
def QKv(T,qR,G):
    r=0
    for m in (1,-1):
        for e in (1,-1):
            v,dv,y,dy,u,x=G.pts(e,m,col(qn))
            r+=m*e*np.sum(qw*QB(T,mul(Xi(u,y),bPhi(v,dv,y,dy,x)),qR))
    return r
def QK(T,qR,G):
    th,wt=gl(-np.pi/2,np.pi/2,n); r=0
    for side,x in ((1,-G.t),(-1,G.t)):                 # right arc -iR->iR, left arc iR->-iR
        ze=side*G.R*np.exp(1j*th); dz=1j*ze*wt
        f,w=gl(0,1,16)
        Z,Fv=np.meshgrid(ze,f,indexing='ij'); v=(Fv*x).reshape(-1,1)+0j; z=Z.reshape(-1,1)+v
        r+=.25*np.sum((dz[:,None]*w[None,:]*x).ravel()*QB(T,mul(J(z),O(v)),qR))
    return r
def residue(T,qR):
    """-(2 pi i/4) c(0) Res_{zeta=0} J(zeta)O(0)|0>; c e^{-3phi/2}Delta Theta taken from the collision"""
    k=np.exp(2j*np.pi*np.arange(32)/32)*.1+0j
    return .25*2j*np.pi*np.mean(k*plain(T,mul(J(k),c(0j*k),O(0j*k)),qR))   # J c O = - c J O
def main():
    worst=0; tab=[]; seen={'A':0,'B':0,'C':0}
    for G in (Geo(),Geo(R=.5),Geo(3.,.3,.4),Geo(2.3,.3,.45)):
        for ch in 'ABC':
            for nm,T,qR in tests(ch):
                C,Vt,F=S_up(T,qR,G,True); S=C+Vt+F; res=residue(T,qR) if ch=='A' else 0
                k=QK(T,qR,G) if ch=='A' else 0; kv=QKv(T,qR,G); Sc=abs(C)+abs(Vt)+abs(F)
                assert Sc>0
                d=abs(S-(res-k+kv))/Sc; assert d<1e-8,(nm,S,res,k,kv); worst=max(worst,d)
                bad=abs(S-(res-k-kv))/Sc
                if bad>1e-5: seen[ch]+=1
                if ch=='C': assert abs(C-kv)>1e-6*Sc              # without the verticals it fails
                if G.al==3 and G.rho==1/6: tab.append((G.R,nm,S,res,k,kv,bad))
    for r in tab:
        if r[0]==.4: print('R=%.1f %-32s S=%s res=%s Q_BK=%s Q_BK_v=%s | wrong-sign defect %.1e'%(r[0],r[1],*[f'{complex(a):.6g}' for a in r[2:6]],r[6]))
    assert all(seen.values())
    print('channels in which sigma=+1 is excluded:',seen)
    print(f'PASS S_up = residue - Q_B K + Q_B K_v, worst relative defect {worst:.1e}'); print('ALL PASS')
if __name__=='__main__': main()
