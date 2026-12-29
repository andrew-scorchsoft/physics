"""Interacting check (D269 referee): square Ising with neighbour coupling K and diagonal coupling rK, disordered phase.
Row-to-row operator is >=0 for r<=1/2, and the lattice is the same along x and t. One-particle energies E(k) on a ring.
Claim (isolated particle): tanh(E/4)/tan(k/4) never rises with k.  Equivalent slope test between neighbouring k."""
import numpy as np, time
t0=time.time(); 
def run(L,K,r):
    n=1<<L; s=1-2*((np.arange(n)[:,None]>>np.arange(L))&1)
    rowE=np.exp(.5*K*(s*np.roll(s,1,1)).sum(1)); nb=s+r*np.roll(s,1,1)+r*np.roll(s,-1,1)
    rot=((np.arange(n)<<1)&(n-1))|(np.arange(n)>>(L-1)); flip=n-1-np.arange(n)
    T=rowE[:,None]*np.exp(K*(s@nb.T))*rowE[None,:]
    seen=np.zeros(n,bool); orb=[]
    for a in range(n):
        if not seen[a]:
            o=[a]; b=rot[a]
            while b!=a: o.append(b); b=rot[b]
            seen[o]=True; orb.append(o)
    lo=[];top=None;out=[]
    for m in range(L//2+1):
        best=[]
        for par in (1,-1):
            V=[]
            for o in orb:
                if (m*len(o))%L: continue
                v=np.zeros(n,complex); v[o]=np.exp(2j*np.pi*m*np.arange(len(o))/L); V.append(v)
            V=np.array(V).T; V=V+par*V[flip]; u,sv,_=np.linalg.svd(V,full_matrices=False); V=u[:,sv>1e-8]
            w=np.linalg.eigvalsh(V.conj().T@T@V); lo.append(w[0]/w[-1])
            if m==0 and par==1: top=w[-1]
            if par==-1: out.append(np.log(top/w[-1]))
    return np.array(out),min(lo)
for r,Ks in ((0.,(.30,.38)),(.5,(.17,.21,.23))):
    for K in Ks:
        E,lo=run(10,K,r); k=2*np.pi*np.arange(6)/10; q=np.tanh(E[1:]/4)/np.tan(k[1:]/4)
        print("r=%.1f K=%.2f lowest eigenvalue/top %.0e  E(k)="%(r,K,lo),np.round(E,3)," ratio steps<0:",(np.diff(q)<0).all(),"max q_{n+1}/q_n=%.3f"%(q[1:]/q[:-1]).max(),"%.0fs"%(time.time()-t0))
