from glow import *
for N,R in((500,12),(1000,8),(2000,5),(4000,2)):
    acc=[]
    for r in range(R):
        rng=np.random.default_rng(7*N+r);p,T=sprinkle(N,4,rng)
        C=causal(p);L=C*((C@C)<.5);D=(L.T-L).astype(float)/(2*np.pi*np.sqrt(6))
        lam,v=np.linalg.eigh(1j*D);M=int(N**.75);k=np.argsort(lam)[-min(M,(lam>1e-12).sum()):]
        W=(v[:,k]*lam[k])@v[:,k].conj().T
        rad=np.linalg.norm(p[:,1:],axis=1);u=(p[:,0]+rad)/(T/2);w=(p[:,0]-rad)/(T/2)
        h=np.where((abs(u)<1)&(abs(w)<1),np.cos(np.pi*u/2)**2*np.cos(np.pi*w/2)**2,0);dg=W.diagonal().real
        mid=(abs(u)<.5)&(abs(w)<.5);z=[dg[mid].mean(),L.sum()/N]
        for n in(3,4):z+=[(h@W**n@h).real/(h@h),(h*h*dg**n).sum()/(h@h)]
        acc.append(z)
    a=np.mean(acc,0);print(f"truncated to N^.75 modes N={N} T={T:.2f} w_mid={a[0]:.4f} links/pt={a[1]:.1f} n3 {a[2]:.2e}/{a[3]:.2e} n4 {a[4]:.2e}/{a[5]:.2e}",flush=True)
