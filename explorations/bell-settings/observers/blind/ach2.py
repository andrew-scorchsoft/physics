# limit model: l blocks, phases w_i = tau^2/(2 sqrt l) * N(0,1), product states by see-saw.
import numpy as np, sys
q=int(sys.argv[2]); K=np.arange(1,42,2); F=2/(np.pi*K)*np.sin(np.pi*K/2)
u=np.exp(2j*np.pi*np.arange(q)/q); P=24
ph=(np.arange(P)+.5)*2*np.pi/P
E=np.exp(1j*np.outer(K,ph))
def ops(w):
    p=int(round(w*q/(2*np.pi)))
    # U=clock, V=shift^p : UV = e^{i 2 pi p/q} VU
    Us=[np.diag(u**k) for k in K]; Vs=[np.roll(np.eye(q),(p*k)%q,axis=0).astype(complex) for k in K]
    return np.array(Us),np.array(Vs)
# shift^p has gcd degeneracy: add generic: use U=clock^1,V=shift^p; if p=0, V=I (fully commuting) fine.
def run(l,tau,c,rng,mode,starts=4,it=30):
    # blocks 2..l carry product states used through their whole translation orbit; block 1 uses the optimal two-outcome observable
    g=np.exp(-(c*tau*K)**2/2)*F
    w=tau**2/(2*np.sqrt(l))*rng.standard_normal(l); w=w[np.argsort(-np.abs(np.sin(w/2)))]  # block 1 = least commuting
    O=[ops(x) for x in w]; best=0; ex=lambda i,v:(np.einsum('a,kab,b->k',v.conj(),O[i][0],v),np.einsum('a,kab,b->k',v.conj(),O[i][1],v))
    x=(np.arange(q)+q/2)%q-q/2
    for s in range(starts if l>1 else 1):
        psi=[None]; cu=np.ones((l,len(K)),complex); cv=cu.copy()
        for i in range(1,l):
            if s==0: v=(x==0).astype(complex)
            elif s<3: v=np.exp(-x**2/(2*[0,1,5][s]*max(abs(w[i]),.02)*(q/2/np.pi)**2)).astype(complex)
            else: v=rng.standard_normal(q)+1j*rng.standard_normal(q)
            v/=np.linalg.norm(v); psi.append(v); cu[i],cv[i]=ex(i,v)
        old=0
        for _ in range(it):
            H=np.tensordot(g*cu.prod(0),O[0][0],1)+np.tensordot(g*cv.prod(0),O[0][1],1); H=H+H.conj().T
            e,v=np.linalg.eigh(H); val=np.abs(e).mean()
            if val-old<1e-6: break
            old=val; S=(v*np.sign(e))@v.conj().T
            s1=np.einsum('ab,kba->k',S,O[0][0])/q; s2=np.einsum('ab,kba->k',S,O[0][1])/q
            for i in range(1,l):
                Cr=np.delete(cu,i,0).prod(0); Dr=np.delete(cv,i,0).prod(0)
                H=np.tensordot(g*Cr*s1,O[i][0],1)+np.tensordot(g*Dr*s2,O[i][1],1); H=H+H.conj().T
                e,v=np.linalg.eigh(H); cu[i],cv[i]=ex(i,v[:,-1])
        best=max(best,val)
    return best
R=int(sys.argv[1])
for c in (.05,):
 for tau0 in (0,):
  for l in (1,2,3,4,6,8):
    tau=2*(l**.25 if tau0 else 1); base=2*2*(np.exp(-(c*tau*K)**2/2)*F**2).sum()
    rng=np.random.default_rng(5); x=np.array([2*run(l,tau,c,rng,'') for _ in range(R)])
    print(f"c={c} tau={tau:.2f} l={l:2d} X-only {base:.4f} achieved {x.mean():.4f}+-{x.std()/np.sqrt(R):.4f} excess {x.mean()-base:.4f}+-{x.std()/np.sqrt(R):.4f}, above 2 in {np.mean(x>2):.2f}",flush=True)
