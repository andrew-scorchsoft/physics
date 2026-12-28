"""K2, K3. One state at a time: SJ and "smooth first" (Gam = 1 + exp(-d^2/4 s0^2)), for links and for the averaged rule on the same points.
Usage: state4.py N seed links.so s0 lam"""
from web4 import *
N,seed=int(sys.argv[1]),int(sys.argv[2]); s0=float(sys.argv[4]) if len(sys.argv)>4 else 1.5; lam=float(sys.argv[5]) if len(sys.argv)>5 else 1.
rng=np.random.default_rng(1000+seed); p,T=sprinkle(4,N,rng); D=link_rule(p,sys.argv[3]); M=mean_rule(p); F,c=blobs(p,T,s0,1.4,rng); G=(F,lam*c*(4*pi*s0*s0)**2)
r=np.linalg.norm(p,axis=1); near=rng.choice(np.argsort(r)[:max(80,N//200)],6,False); E=np.zeros((N,6)); E[near,range(6)]=1
cen=np.zeros((1,4)); sig=[1.,1.5,2.5,4.]; B=np.stack([np.exp(-((p-z)**2).sum(1)/(2*s*s))/(2*pi*s*s)**2 for s in sig for z in cen],1)
res=[]
for X in (D,M):
    for g in (None,G): res.append([quad_abs(X,E,g).mean()]+[quad_abs(X,B[:,i:i+1],g).mean()*16*pi**2*s*s for i,s in enumerate(sig)])
print(f"N={N} T={T:.2f} seed={seed} s0={s0} lam={lam} "+" ".join(f"{n}: "+" ".join(f"{v:.4f}" for v in q)+" |" for n,q in zip(("links-SJ","links-smooth","mean-SJ","mean-smooth"),res)),flush=True)
