"""Independent check of claim 1 (Law 1) in 1+1 dimensions, two-particle sector, momentum grid.
V_x|p1,p2> -> int dmu(q1)dmu(q2) F F e^{i(p-q)x}|q1,q2>.  Integrating over x gives delta^2(P'-P).
We do x and t sums directly (no delta functions), and compute the change of average momentum and energy.
Also: is S(x) local? Size of its commutator with phi(y) at equal times.
"""
import numpy as np
m1,m2,Lam=1.0,1.7,0.8
N=81; p=np.linspace(-4,4,N); dp=p[1]-p[0]
E1=np.sqrt(p*p+m1*m1);E2=np.sqrt(p*p+m2*m2)
def F(E): 
    Q2=(p[:,None]-p[None])**2-(E[:,None]-E[None])**2
    return np.exp(-Q2/(2*Lam**2))
# orthonormal discretised states: |p) with weight sqrt(dp/(2pi 2E))
g1=np.sqrt(dp/(2*np.pi*2*E1));g2=np.sqrt(dp/(2*np.pi*2*E2))
S1=g1[:,None]*F(E1)*g1[None];S2=g2[:,None]*F(E2)*g2[None]
def packet(E,p0,s): 
    v=np.exp(-(p-p0)**2/(4*s*s)).astype(complex); return v/np.linalg.norm(v)
def go(p10,p20,s=0.35):
    psi=np.outer(packet(E1,p10,s),packet(E2,p20,s))
    xs=np.arange(-24,24,0.35); ts=np.arange(-24,24,0.35)
    tot=0;d=dict(p1=0,p2=0,E1=0,E2=0)
    prob=np.zeros((N,N)); back=np.zeros((N,N),complex)
    for t in ts:
        for x in xs:
            u1=np.exp(1j*(p*x-E1*t));u2=np.exp(1j*(p*x-E2*t))
            f=(u1.conj()[:,None]*(S1@((u1[:,None]*psi*u2[None]))@S2.T))*u2.conj()[None]
            prob+=abs(f)**2
            b=(u1.conj()[:,None]*(S1@(u1[:,None]*f*u2[None])@S2.T))*u2.conj()[None]
            back+=b
    w=0.35**2; prob*=w; back*=w
    rate=prob.sum()
    dist=prob-np.real(psi.conj()*back)       # change of the momentum distribution / lam
    q=lambda A:float((dist*A).sum())
    print(f"packets at {p10},{p20}: chance/lam {rate:.5f}  prob. kept {dist.sum():.1e}  d<p1> {q(p[:,None]):+.5f} d<p2> {q(p[None]):+.5f} d<E1> {q(E1[:,None]):+.5f} d<E2> {q(E2[None]):+.5f}")
go(0.0,0.0); go(0.8,-0.8); go(1.5,0.0)
# locality of S: [S(0),phi(y)] = -(positive-frequency part): one-particle kernel K(y)=int dmu(q) F(q,p) e^{iqy} for p=0
q=np.linspace(-60,60,240001);Eq=np.sqrt(q*q+1)
f=np.exp(-((q)**2-(Eq-1)**2)/(2*Lam**2))/(4*np.pi*Eq)
for y in (0.5,1,2,4): print("spacelike commutator size at distance",y,":",abs(np.sum(f*np.exp(1j*q*y))*(q[1]-q[0])))
