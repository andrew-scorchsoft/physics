from rate import *; from scipy.special import i1,k1
for K in (5,7):
    x,w,r,T=load(K); R2=r*r; d=np.load(f'M{K}.npz'); X=d['x']; rr=np.load(f'step{K}.npz')['r']**2
    A=np.sum(w*x*R2); print('G large-s: (8pi eps b0^2)^(1/4)', (8*np.pi*r[0]**2)**.25)
    for eps in (.01,.03,.1,.3):
        s=solve(eps,x,w,R2); dP=(Phi(s+1e-5,x,w,R2)-Phi(s-1e-5,x,w,R2))/2e-5
        m=d[str(eps)]; pole=lambda t: 2*s/abs(dP)*s*i1(s*t)/(4*np.pi*t)/eps**2
        rat=[float(m[int(round(t/.02))]/pole(t)) for t in (6,10,20,32)]
        lead=[float(m[-1]/(np.exp(s*32)*(s/2/np.pi/32)**1.5/abs(dP)/eps**2))]
        # running mean over 0.64/0.70 (period of rhat^2)
        n=int(round({5:.643,7:.696}[K]/.02)); env=np.convolve(m,np.ones(n)/n,'valid'); xe=X[:len(env)]+n*.01
        rng=(xe>1.8); j=np.argmin(np.where(rng,env,9)); dm=np.diff(env); mn=[(round(float(xe[i+1]),2),float('%.3g'%env[i+1])) for i in range(len(dm)-1) if dm[i]<0<=dm[i+1]]
        ge=np.convolve(rr,np.ones(n)/n,'valid'); ex=env-ge; c=next(float(xe[i]) for i in range(len(xe)) if ex[i]>ge[i] )
        lastfall=[round(float(X[i+1]),2) for i in range(len(m)-2) if m[i+1]<m[i]][-1]
        print(K,eps,'M/pole term',np.round(rat,5),'M/leading asym at 32',np.round(lead,3),'env min',mn,'noise>mean^2 from',round(c,2),'m never falls after',lastfall,'plateau m',2*np.pi*eps*A*A)
