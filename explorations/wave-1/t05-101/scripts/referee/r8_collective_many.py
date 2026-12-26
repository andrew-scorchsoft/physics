"""Collective clocks (N two-level atoms, everything degenerate) and many-level sacrifice, own code."""
import numpy as np
from functools import reduce
from r1_attack_lib import gen
sx=np.array([[0,1.],[1,0]]);sz=np.diag([1.,-1])
def coll(s,N):return sum(reduce(np.kron,[s if i==j else np.eye(2) for i in range(N)]) for j in range(N))/2
def rep(name,H,L,k):
    ev=np.linalg.eigvals(gen(H,[np.sqrt(k)*L]));E=np.diag(H)
    for w in sorted({round(abs(a-b),9) for a in E for b in E if abs(a-b)>1e-9}):
        z=ev[(ev.imag<w-1e-7)&(ev.imag>.9*w)]
        if len(z):
            r=-z.real/np.sqrt(w*w-z.imag**2);i=np.argmin(r);print(f"  {name}: w={w}, best ratio {r[i]:.4f} at slowdown {1-z[i].imag/w:.4f}")
print("Collective watching, weak")
for N in (2,3):
    rep(f"N={N}, total spin along x",coll(sz,N),coll(sx,N),.05)
    g=np.zeros(2**N);g[0]=g[-1]=2**-.5;rep(f"N={N}, projector on GHZ state",coll(sz,N),np.outer(g,g),.2)
    p=np.ones(2**N)*2**(-N/2);rep(f"N={N}, projector on all-plus",coll(sz,N),np.outer(p,p),.2)
print("Many levels, one sacrificed, my own construction: solve for |phi|^2 from interlacing, random levels")
rng=np.random.default_rng(8)
for d in (3,8,14):
    E=np.sort(rng.normal(size=d));E-=E.mean();m=np.searchsorted(E,0);e=.2*min((E[1:]-E[:-1]).min()/abs(E).max(),1)
    k=(1-e)*np.delete(E,m)
    A=np.array([1/(E-x) for x in k]);A=np.vstack([A,np.ones(d)]);v=np.linalg.solve(A,np.r_[np.zeros(d-1),1])   # secular equation
    phi=np.sqrt(v);assert v.min()>0
    P=np.eye(d)-np.outer(phi,phi);z=np.linalg.eigvalsh(P@np.diag(E)@P+50*np.outer(phi,phi))[:-1]
    ev=np.linalg.eigvals(gen(np.diag(E),[1e3*np.outer(phi,phi)]));want=np.subtract.outer(k,k)[~np.eye(d-1,dtype=bool)]
    near=[ev[np.argmin(abs(ev-1j*x))] for x in want]
    print(f"  d={d} e={e:.4f}: levels off by {abs(np.sort(z)-k).max():.0e}; {len(want)//2} live ticks, worst frequency error {max(abs(n.imag-x) for n,x in zip(near,want)):.0e}, worst rate {max(-n.real for n in near):.1e}, smallest limit {min(abs(want))/(1-e)*np.sqrt(2*e-e*e):.1e}")
