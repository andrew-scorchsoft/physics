"""Referee's test of Theorem 1's law where the ordinary field can't contribute.
Blobs are Gaussians of width s times exp(i q x), q in space, with s*q = 4, so they hold only spacelike waves (up to about e^-8).
The averaged commutator of such blobs is zero, so all the noise is the web's. The predicted random part is then the same as for plain blobs of width s.
Prints half the trace norm per volume, in units of s^2 H(0) = 1/(16 pi^2 s^2), times s^4, for the link rule and for exp(-V) on the same points.
Usage: spacelike.py links.so N webs nvec s..."""
import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','quiet-vacuum'))
from web4 import *
lib,N,webs,nv=sys.argv[1],*map(int,sys.argv[2:5]); S=[float(x) for x in sys.argv[5:]]; res={s:[] for s in S}
def tn(X,F,rng,k=60):
    o=[]
    for _ in range(nv):
        g=rng.choice([-1.,1.],F.shape[1]).astype(complex); m=len(g); k=min(k,m); Q=np.zeros((k,m),complex); Q[0]=g/m**.5; al=[];be=[]
        f=lambda u:F.conj().T@(1j*(X@(F@u)))
        for j in range(k):
            w=f(f(Q[j])); al.append((Q[j].conj()@w).real)
            for _ in (0,1): w-=Q[:j+1].T@(Q[:j+1].conj()@w)
            if j+1<k: b=np.linalg.norm(w); be.append(b); Q[j+1]=w/b
        l,V=np.linalg.eigh(np.diag(al)+np.diag(be,1)+np.diag(be,-1)); o.append(m*(V[0]**2@np.sqrt(np.maximum(l,0))))
    return np.mean(o)
for w in range(webs):
    rng=np.random.default_rng(7000+w); p,T=sprinkle(4,N,rng); D=link_rule(p,lib); M=mean_rule(p)
    for s in S:
        F,c=blobs(p,T,s,1.4,rng); q=4/s; r=[]
        for G in (sp.diags(np.exp(1j*q*p[:,1]))@F,): r+=[tn(X,G.tocsr(),rng)*c/2/N*16*np.pi**2*s**6 for X in (D,M)]
        res[s].append(r)
for s in S:
    a=np.array(res[s]); e=a.std(0,ddof=1)/webs**.5; m=a.mean(0); print(f"N={N} T={T:.2f} s={s} webs={webs} | links {m[0]:.4f}+-{e[0]:.4f} | averaged rule, same points {m[1]:.4f}+-{e[1]:.4f}",flush=True)
