# limit model: l blocks, phases w_i = tau^2/(2 sqrt l) * N(0,1), product states by see-saw.
import numpy as np, sys
q=48; K=np.arange(1,16,2); F=2/(np.pi*K)*np.sin(np.pi*K/2)
u=np.exp(2j*np.pi*np.arange(q)/q); P=24
ph=(np.arange(P)+.5)*2*np.pi/P
E=np.exp(1j*np.outer(K,ph))
def ops(w):
    p=int(round(w*q/(2*np.pi)))
    # U=clock, V=shift^p : UV = e^{i 2 pi p/q} VU
    Us=[np.diag(u**k) for k in K]; Vs=[np.roll(np.eye(q),(p*k)%q,axis=0).astype(complex) for k in K]
    return np.array(Us),np.array(Vs)
# shift^p has gcd degeneracy: add generic: use U=clock^1,V=shift^p; if p=0, V=I (fully commuting) fine.
def run(l,tau,c,rng,mode,starts=4,it=40):
    g=np.exp(-(c*tau*K)**2/2)*F
    w=tau**2/(2*np.sqrt(l))*rng.standard_normal(l)
    O=[ops(x) for x in w]; best=0
    for s in range(starts):
        psi=[]
        for i in range(l):
            if s==0: v=np.zeros(q,complex); v[0]=1
            elif s==1: v=np.exp(-((np.arange(q)+q/2)%q-q/2)**2/(2*max(abs(w[i]),.02)*(q/2/np.pi)**2)).astype(complex)
            elif s==2 : v=np.exp(-((np.arange(q)+q/2)%q-q/2)**2/(2*(5*max(abs(w[i]),.02))*(q/2/np.pi)**2)).astype(complex)
            else: v=rng.standard_normal(q)+1j*rng.standard_normal(q)
            psi.append(v/np.linalg.norm(v))
        cu=np.array([[np.vdot(psi[i],O[i][0][k]@psi[i]) for k in range(len(K))] for i in range(l)])
        cv=np.array([[np.vdot(psi[i],O[i][1][k]@psi[i]) for k in range(len(K))] for i in range(l)])
        old=0
        for _ in range(it):
            for i in range(l):
                C=cu.prod(0); D=cv.prod(0)
                a=2*np.real((g*C)@E); b=2*np.real((g*D)@E)
                if mode=='cov':
                    S=np.sign(a[:,None]+b[None,:]); s1=E@S.mean(1)/P; s2=E@S.mean(0)/P
                else:
                    s0=np.sign(2*np.real((g*(C+D)).sum())) or 1.; s1=s2=np.full(len(K),s0)
                Cr=np.delete(cu,i,0).prod(0); Dr=np.delete(cv,i,0).prod(0)
                H=np.tensordot(g*Cr*s1,O[i][0],1)+np.tensordot(g*Dr*s2,O[i][1],1); H=H+H.conj().T
                e,v=np.linalg.eigh(H); psi[i]=v[:,-1]
                cu[i]=[np.vdot(psi[i],O[i][0][k]@psi[i]) for k in range(len(K))]
                cv[i]=[np.vdot(psi[i],O[i][1][k]@psi[i]) for k in range(len(K))]
            C=cu.prod(0); D=cv.prod(0)
            a=2*np.real((g*C)@E); b=2*np.real((g*D)@E)
            val=np.abs(a[:,None]+b[None,:]).mean() if mode=='cov' else abs(2*np.real((g*(C+D)).sum()))
            if val-old<1e-6: break
            old=val
        best=max(best,val)
    return best
c=.05; R=int(sys.argv[1])
for tau0 in (0,1):
  for l in (1,2,3,4,6,8,12,16,24):
    tau=2*(l**.25 if tau0 else 1)
    a2=2*np.real((np.exp(-(c*tau*K)**2/2)*F)@E); base=2*np.abs(a2).mean(); top=2*abs(2*(np.exp(-(c*tau*K)**2/2)*F).sum())
    out=[]
    for mode in('cov','sup'):
        rng=np.random.default_rng(5); x=2*np.array([run(l,tau,c,rng,mode) for _ in range(R)])
        out+= [x.mean(),x.std()/np.sqrt(R)]
    print(f"tau={tau:.2f} l={l:2d} classical {base:.4f} cov {out[0]:.4f}+-{out[1]:.4f} | state-sup {out[2]:.4f}+-{out[3]:.4f} single-axis sup {top:.4f}",flush=True)
