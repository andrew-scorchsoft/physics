"""1. Lemma 2 rederived: F(k) = int dM(L) |h(L^-1 k)|^2 by fixing k and integrating over boosts and turns directly.
   With t = S^-1 k (a point on the sphere |t|=|k|), q = B_eta^-1 t. Bound: 2E (2pi)^d <E^-d>_h.
2. The bound for fermion pairs: r^2 <= x(1-x)."""
import numpy as np, cvxpy as cp
from math import gamma,pi
rng=np.random.default_rng(3); S=lambda d: 2*pi**(d/2)/gamma(d/2) if d>1 else 1.
def h2(q,m,shape):                      # |h|^2, unnormalised, in p_z>=0
    c,w=shape; r2=((q-c)**2).sum(-1)/w**2; return np.where((r2<1)&(q[...,0]>=0),(1-np.minimum(r2,1))**2,0.)
def test(d,m,shape,ks,M=1500000):
    c,w=shape; u=rng.uniform(-1,1,(M,d))*w+c; E=np.sqrt((u**2).sum(1)+m*m); H=h2(u,m,shape); vol=(2*w)**d
    nor=vol*np.mean(H/(2*E))/(2*pi)**d; mom=vol*np.mean(H/(2*E)/E**d)/(2*pi)**d/nor; out=[]
    for k in ks:
        Ek=np.hypot(k,m); em=np.arccosh(max(1+1e-9,Ek/max(m,1e-9))) if m>0 else np.log(2*k/.05); eta=rng.uniform(0,em,M)
        if d==1: t=np.full((M,1),float(k))
        else: t=rng.normal(size=(M,d)); t*=k/np.linalg.norm(t,axis=1)[:,None]
        # narrow the angles for d>1: sample t_z near its largest values
        if d>1:
            cth=1-(1-(-1))*rng.random(M)**6; jac=2*6*((1-cth)/2)**(5/6)
            if d==3: pdf=.5
            else: pdf=1/(pi*np.sqrt(np.maximum(1-cth**2,1e-300)))
            sth=np.sqrt(np.maximum(1-cth**2,0))
            if d==3: ph=2*pi*rng.random(M); t=k*np.stack([cth,sth*np.cos(ph),sth*np.sin(ph)],1)
            else: t=k*np.stack([cth,sth*rng.choice([-1,1],M)],1)
            W=jac*pdf
        else: W=1.
        q=t.copy(); q[:,0]=t[:,0]*np.cosh(eta)-Ek*np.sinh(eta)
        v=W*S(d)*np.sinh(eta)**(d-1)*np.cosh(eta)*em*h2(q,m,shape)/nor
        out.append((v.mean()/(2*Ek*(2*pi)**d*mom)))
    return out
print("F(k)/bound at |k| = 0.5, 1, 2, 5, 20, 100")
for d in (1,2,3):
    for m in (1.,0.):
        for sh in ((np.eye(d)[0]*.3,.29),(np.eye(d)[0]*1.,.5)):
            print(f" d={d} m={m:.0f} centre {sh[0][0]:.1f}", " ".join(f"{x:.3f}" for x in test(d,m,sh,(.5,1,2,5,20,100))))
print("\n d=1, m=0, one packet moving each way: n(k)=mu for |k|<2, else 0. Smallest n_g+n_h over boosts, packets at |p| in [1,1.5]:")
nn=lambda k: float(abs(k)<2); q=np.linspace(1,1.5,2001)
print("  ",min(np.mean(np.abs(q*np.exp(e))<2)+np.mean(np.abs(q*np.exp(-e))<2) for e in np.linspace(0,30,3001)),"mu at every boost, yet the density is 4mu/2pi: the count fails here")
s=np.diag([1.],1);Z=np.diag([1.,-1]);I=np.eye(2);g=np.kron(s,I);h=np.kron(Z,s);Y=g@h
print("\nFermion pair, largest r^2 over all legal maps that pass the partial transpose, against x(1-x)")
for x in (.02,.2,.35,.5,.7):
    P,Q=[cp.Variable((4,4),symmetric=True) for _ in 'ab'];R=cp.Variable((4,4))
    con=[cp.trace(P)==1,cp.trace(Q)==1,cp.trace(R)==0,cp.trace(h.T@h@P)==x,cp.bmat([[P,R.T],[R,Q]])>>0,cp.bmat([[P,R],[R.T,Q]])>>0]
    p=cp.Problem(cp.Maximize(cp.trace(Y@R)),con);p.solve(solver="CLARABEL");print(f"  x={x}: {p.value**2:.5f}   {x*(1-x):.5f}")
