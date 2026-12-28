"""Is the rate a choice of state? (a) other pure Gaussian states with the same commutator: weighted SJ
W_mu = mu^-1/2 Pos(mu^1/2 iD mu^1/2) mu^-1/2; (b) wxx_c,c3,c4: window fixed in absolute size (gauss sigma 1 in 4D, 5 in 2D) while the region grows.
usage states.py dim m2 N seeds out"""
from glow import *; import sys,json,time
dim=int(sys.argv[1]); m2=float(sys.argv[2]); N=int(sys.argv[3]); s0,s1=map(int,sys.argv[4].split(":")); out=sys.argv[5]
for s in range(s0,s1):
    r=np.random.default_rng([dim,N,s]); t0=time.time(); X,T=diamond(dim,N,r); n=len(X)
    G=KA(upper(X,dim),dim,m2); D=G.T-G; del G
    t=X[:,0]; rr=np.sqrt((X[:,1:]**2).sum(1)); G=windows(X,T,dim); g=G["gauss.1"]; h=np.exp(-(t*t+rr**2)/(2*((1.0 if dim==4 else 5.)**2)))
    mus={"SJ":np.ones(n),"soft":.05+(np.cos(np.pi*(t+rr)/T)*np.cos(np.pi*(t-rr)/T))**2,"random":np.random.default_rng(s).uniform(.3,1.7,n)}
    rec=dict(dim=dim,m2=m2,N=N,n=n,seed=s,T=T,st={})
    for nm,mu in mus.items():
        q=np.sqrt(mu); B=(q[:,None]*D)*q; e,Q=np.linalg.eigh(B.T@B); R=((Q*(np.sqrt(np.clip(e,0,None))/2))@Q.T)/q[:,None]/q; del B,Q
        d=np.diag(R); z=dict(wxx=float((g*g*d).sum()/(g*g).sum()),wxx_all=float(d.mean()),wxx_c=float((h*h*d).sum()/(h*h).sum()))
        for k in (3,4):
            M=rew(R,D,k); z["q%d"%k]=float(g@M@g/(g@g)); z["c%d"%k]=float(h@M@h/(h@h)); z["d%d"%k]=float((g*g*d**k).sum()/(g@g)); del M
        rec["st"][nm]=z
    rec["sec"]=time.time()-t0; open(out,"a").write(json.dumps(rec)+"\n")
