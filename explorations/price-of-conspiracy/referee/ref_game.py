"""Exact small versions of game G. Kernel N(w)=Pr(w in z*chi_L); value = d 2^-d sum_{A,B} N(uv)."""
import numpy as np, itertools, math
rng=np.random.default_rng(2)
def par(a): 
    a=np.asarray(a).copy();r=0*a
    while a.any(): r^=a&1;a>>=1
    return r
def wht(f):
    f=f.astype(float).copy();h=1;n=len(f)
    while h<n:
        f=f.reshape(-1,2,h);f=np.stack([f[:,0]+f[:,1],f[:,0]-f[:,1]],1).reshape(-1);h*=2
    return f
def setup(D,m,q,eta,ns):
    d=2**D;t=np.arange(d);chi=1-2*par(t[:,None]&t[None,:])
    pw=1<<t; chim=((chi<0)*pw).sum(1)            # characters as bitmasks
    c=rng.integers(0,d,(ns,m));g=rng.normal(size=(ns,m))
    G=np.einsum('nm,nmt->nt',g,chi[c]); zm=((G<0)*pw).sum(1)
    pc=par(np.arange(2**d)&0) if 0 else np.array([bin(i).count('1') for i in range(2**d)])
    noise=(1-2*eta)**pc
    cJ=[np.bitwise_xor.reduce(c[:,list(J)],1) if J else np.zeros(ns,int) for k in range(q+1) for J in itertools.combinations(range(m),k)]
    lam=[wht(np.bincount(zm^chim[cj],minlength=2**d)/ns)*noise for cj in cJ]
    N=np.zeros(2**d); seen=np.zeros((ns,d),bool)
    for cj in cJ:
        new=~seen[np.arange(ns),cj]; seen[np.arange(ns),cj]=True
        N+=np.bincount((zm^chim[cj])[new],minlength=2**d)/ns
    Nh=wht(N)*noise
    zh=(np.sign(G)@chi.T)/d
    # quantum value: noise attenuates exactly: E zhat^2 -> (1-2eta)^2 zhat^2 + (1-(1-2eta)^2)/d
    r=(1-2*eta)**2; Q=((r*zh**2+(1-r)/d)*seen).sum(1).mean()
    return d,chim,pc,lam,Nh,Q,seen.sum(1).mean()/d
def cosets(d,chim):
    n=2**d;lab=np.full(n,-1);els=[]
    for u in range(n):
        if lab[u]<0: e=u^chim;lab[e]=len(els);els.append(e)
    return np.array(els)
def climb(d,Nh,els,starts):
    best=0;n=2**d;V=[]
    for s in range(starts):
        pick=els[np.arange(len(els)),rng.integers(0,d,len(els))]
        if s%2: # structured start: nearest to a random direction (Khot-Vishnoi style cheat)
            v=rng.normal(size=d)if s%4==1 else np.ones(d)+.01*rng.normal(size=d)
            sc=((1-2*((els[...,None]>>np.arange(d))&1))*v).sum(-1);pick=els[np.arange(len(els)),sc.argmax(1)]
        old=-1
        while 1:
            B=np.zeros(n);B[pick]=1; f=wht(wht(B)*Nh)/n
            sc=f[els];pick=els[np.arange(len(els)),sc.argmax(1)];v=sc.max(1).sum()*d/n
            if v<=old+1e-12:break
            old=v
        V.append(old)
        if old>best:best=old;AB=(pick.copy(),B.copy())
    return best,AB,np.median(V)
if __name__=="__main__":
    # Fourier formula, brute force, for fixed z and c
    for D in(1,2,3):
        d=2**D;t=np.arange(d);chim=((par(t[:,None]&t[None,:])==1)*(1<<t)).sum(1);els=cosets(d,chim);lab=np.zeros(2**d,int)
        for i,e in enumerate(els):lab[e]=i
        for _ in range(50):
            pa,pb=[els[np.arange(len(els)),rng.integers(0,d,len(els))] for _ in'ab']
            z=rng.integers(2**d);c=rng.integers(d);u=np.arange(2**d)
            direct=np.mean((pa[lab[u]]^pb[lab[u^z]])==(z^chim[c]))
            A=np.zeros(2**d);A[pa]=1;B=np.zeros(2**d);B[pb]=1
            w=1-2*par(u&(z^chim[c]));four=d*(wht(A)*wht(B)*w).sum()/4.0**d
            assert abs(direct-four)<1e-12
    print("Fourier formula agrees with brute force for D=1,2,3")
    print("D m q eta | quantum | |L|/d | classical best (median start) | Fourier union bound | split bound")
    for D,m,q,eta in[(1,1,1,.05),(2,2,1,.05),(2,1,1,.02),(3,1,1,.02),(3,2,1,.05),(3,3,1,.1),(4,1,1,.02),(4,2,1,.05),(4,3,1,.1),(4,4,2,.1),(4,8,1,.1)]:
        d,chim,pc,lam,Nh,Q,tr=setup(D,m,q,eta,300000);els=cosets(d,chim)
        v,(pA,B),med=climb(d,Nh,els,40 if D<4 else 24)
        A=np.zeros(2**d);A[pA]=1;Ah=wht(A)/2**d;Bh=wht(B)/2**d
        fu=sum(d*(Ah*Bh*l).sum() for l in lam)
        L=math.log(d);tot=0
        for l in lam:
            opts=[]
            for k in range(0,int(2*L)+1):
                lev=d*(1/d**2)*((2*math.e*L/k)**k if k else 1)
                hi=np.abs(l[pc>k]);opts.append(lev+(hi.max() if hi.size else 0))
            tot+=min(opts)
        # level-k inequality tested on the optimised sets
        for k in range(1,int(2*L)+1):
            assert (Ah[pc<=k]**2).sum()<=(2*math.e*L/k)**k/d**2+1e-12
        assert v<=fu+1e-9<=tot+1e-9
        print(f"{D} {m} {q} {eta} | {Q:.4f} | {tr:.4f} | {v:.4f} ({med:.4f}) | {fu:.4f} | {tot:.3f}")
