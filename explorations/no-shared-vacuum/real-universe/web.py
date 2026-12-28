"""Direct check: SJ state of the link rule on random webs in an expanding radiation universe (comoving box, opposite sides joined,
size 2*eta0 so no signal wraps round). a = eta, time t = eta^2/2, web ends 'today' (eta = 1). Density 1/l^4. Prints for points in the
last 20% of the age: links, W(x,x) against the ceiling kappa sqrt(n)/2, and noise per point for a blob that wiggles in space only."""
import sys,numpy as np, scipy.linalg as sl
N=int(sys.argv[1]); seed=int(sys.argv[2]); rng=np.random.default_rng(seed); K=1/(2*np.pi*6**.5)
rho=N/(8/5); l=rho**-.25; eta=np.sort(rng.random(N)**.2); X=rng.random((N,3))*2
t=eta**2/2; C=np.zeros((N,N),np.float32)
for i in range(N):
    d=abs(X[i]-X[i+1:]); d=np.minimum(d,2-d); C[i,i+1:]=(d*d).sum(1)<(eta[i+1:]-eta[i])**2
P=C@C; L=(C>0)&(P<.5); del P,C
D=K*(L.astype(np.float64)-L.T); n=L.sum(0)+L.sum(1); np_=L.sum(0); del L       # in units l^-2
M=D@D.T; w,V=sl.eigh(M,overwrite_a=True,driver='evd'); s=np.sqrt(np.maximum(w,0)); del M
W=.5*(V*V)@s
late=t>.4; T=.5/l
print("N=%d age=%.2f l | links per point (late) %.1f past, %.1f all | W late %.4f = %.4f age | W/(kappa sqrt n/2) %.3f"%(N,T,np_[late].mean(),n[late].mean(),W[late].mean(),W[late].mean()/T,W[late].mean()/(.5*K*np.sqrt(n[late])).mean()),end=' | ')
for k_phys in (2.5,3.5):          # wave number in 1/l at t~0.42; pick nearest box modes
    e0=np.sqrt(2*.42); a=e0; r=[]
    m=max(1,round(k_phys/l*a*2/(2*np.pi)))
    for ax in range(3):
        for ph in (0,np.pi/2):
            f=np.exp(-((t-.42)/(1.0*l))**2/2)*np.cos(2*np.pi*m/2*X[:,ax]+ph); g=V.T@f; r.append(.5*(g*g*s).sum()/(f*f).sum())
    print("noise k=%.1f: %.3f of W"%(2*np.pi*m/2/a*l,np.mean(r)/W[abs(t-.42)<l].mean()),end='  ')
print(flush=True)
