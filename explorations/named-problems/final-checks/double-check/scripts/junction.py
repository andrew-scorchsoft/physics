# (i) two-shell measure -> (pi/2)A^2 ; (ii) irreducible one-junction term I(0,z,x) decays as boost grows (majorant |f'|, G=delta+|h|)
import numpy as np, sys
from h import *
rng=np.random.default_rng(1); C0=np.pi/24
f,h=coeffs([mpf(-2),mpf(1)],60); hc=np.array([float(q) for q in h])[::-1]
sq=lambda v: v[...,0]**2-(v[...,1:]**2).sum(-1)
def dc(n):  # uniform in J(0,(1,0,0,0))
    out=[];k=0
    while k<n:
        p=rng.random((4*n,4));p[:,1:]-=.5;r=np.linalg.norm(p[:,1:],axis=1);p=p[(r<p[:,0])&(r<1-p[:,0])];out.append(p);k+=len(p)
    return np.concatenate(out)[:n]
def boost(v,e): 
    w=v.copy();w[:,0]=np.cosh(e)*v[:,0]+np.sinh(e)*v[:,1];w[:,1]=np.sinh(e)*v[:,0]+np.cosh(e)*v[:,1];return w
H=lambda V:np.abs(np.polyval(hc,V)); fp=lambda V:np.abs(3-V)*np.exp(-V)
n=1000000;s=1.2; v=C0*s**4
for eta in (0,2,4,6,8,10,12):
    u=s*dc(n); d=np.array([[s,0,0,0.]]); w=boost(s*dc(n),eta); dd=boost(d,eta)
    V=lambda a:C0*sq(a)**2
    I=fp(V(d+dd))[0]+v*(H(V(d-u))*fp(V(u+dd))).mean()+v*(H(V(dd-w))*fp(V(d+w))).mean()+v*v*(H(V(d-u))*H(V(dd-w))*fp(V(u+w))).mean()
    print("eta",eta,"d.d'=%.1f"%(s*s*np.cosh(eta)),"majorant of bypass term %.5f"%I,"  h*h %.4f"%(H(v)**2))
# two-shell measure, light-cone sampling of z: d^4z = (1/2) da * d^3p/... do directly: z^2=a uniform[0,1], E, angles
for T in (5.,20.,100.):
    a,b=rng.random(n),rng.random(n);E=(T*T+a-b)/(2*T);p=np.sqrt(E*E-a);print("T",T,"two-shell measure (exact 1d) ",(np.pi*p/T).mean(),"limit",np.pi/2)
    # brute check
    N=4000000;t=T/2+ (rng.random(N)-.5)*2/T; r=T/2+(rng.random(N)-.5)*2/T
    ok=(t*t-r*r>0)&(t*t-r*r<1)&((T-t)**2-r*r>0)&((T-t)**2-r*r<1);print("   brute force",(4*np.pi*r*r*ok).mean()*4/T/T)
