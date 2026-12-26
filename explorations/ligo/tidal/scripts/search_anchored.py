"""Attack the anchored floors. Free search above rho_m: 5 layers, any jumps, any slope with dp/deps<=s. Half the starting guesses
have a first branch that reaches M0 and then a jump, because an unseeded search misses that corner (see LOG step 7).
Control: at s=1 it must find the second-branch star near 2.7. usage: search_anchored.py s rho_m m seed gens [M0]"""
import sys,numpy as np
from anchored import *
s=float(eval(sys.argv[1])); rm=float(sys.argv[2]); m=float(sys.argv[3]); seed=int(sys.argv[4]); gens=int(sys.argv[5]); M0=float(sys.argv[6]) if len(sys.argv)>6 else 2.0; N=5; R=np.random.default_rng(seed)
pm=sly(rm*RHOS)[0][-1]
B=eos(rm*RHOS,s,[(0,0.,1.)]); pk=peak(*B[:3],pm*1.02,50); a,b=pm,pk[0]
for _ in range(40):
    c=.5*(a+b); a,b=(a,c) if star(*B[:3],c,1e-8)['M']*MU>M0 else (c,b)
P0=(b-pm)   # least pressure (above p_m) at which a jump-free first branch weighs M0
# coordinates: per layer log10 width, jump, slope
wd=lambda a:10**(-2.5+3.5*a)*P0; iw=lambda w:(np.log10(max(w/P0,1e-2))+2.5)/3.5
jp=lambda a:0. if a<.2 else 10**(-2.5+3.8*(a-.2)/.8); ij=lambda j:.2+.8*(np.log10(j)+2.5)/3.8
def layers(x):
    J=[];c=0.
    for i in range(N):
        a=x[3*i:3*i+3]; c+=0. if i==0 else wd(a[0]); J.append((c,jp(a[1]),1. if a[2]<.6 else 1/(1-2.4*(a[2]-.6))))
    return J
def F(x,n=100,full=False):
    P,E,K,_=eos(rm*RHOS,s,layers(x)); g,S=seq(P,E,K,pm*.5,8*s*max(E[-1],.2)+3*P[-1],n,1e-6)
    ok=np.array([bool(r and r['ok']) for r in S]); M=np.array([r['M']*MU if r else 0. for r in S]); top=max(M[ok],default=0.)
    if full: return g,S,ok,M
    if top<M0: return 20+5*(M0-top)
    best=np.inf;dist=9.
    for i in range(n-1):
        if ok[i] and ok[i+1] and (M[i]-m)*(M[i+1]-m)<=0 and M[i]!=M[i+1]:
            t=(m-M[i])/(M[i+1]-M[i]); best=min(best,(1-t)*np.log(S[i]['L'])+t*np.log(S[i+1]['L']))
    return best if np.isfinite(best) else 12.
d=3*N; NP=100; X=R.random((NP,d))
for i in range(NP//2):
    x=R.random(d)*.55; x[1]=0. if R.random()<.7 else R.random()*.6; x[4]=0. if R.random()<.7 else R.random()*.6
    f1=R.random(); w=P0*R.uniform(1.,1.5); x[3]=iw(w*f1); x[6]=iw(w*(1-f1)); x[7]=ij(10**R.uniform(-1.5,1.2)); x[10]=x[13]=0.; X[i]=np.clip(x,0,1)
f=np.array([F(x) for x in X]); ne=NP
second=lambda x:(lambda t:sum(np.diff(t[2].astype(int))==1)+int(t[2][0]))(F(x,300,True))
print('start best',np.exp(f.min()),flush=True)
for g in range(gens):
    for i in range(NP):
        a,b,c=X[R.integers(0,NP,3)]; t=X[i]+.5*(X[f.argmin()]-X[i])*(R.random()<.5)+R.uniform(.3,.9)*(b-c) if R.random()<.7 else a+.7*(b-c)
        t=np.where(R.random(d)<(.85 if R.random()<.5 else .3),t,X[i]); t=np.where((t<0)|(t>1),R.random(d),t); y=F(t); ne+=1
        if y<f[i]: X[i],f[i]=t,y
x=X[f.argmin()]
print(f"s={s:.4f} rho_m={rm} m={m} M0={M0} seed={seed} evals={ne} best={np.exp(f.min()):.4f} refined={np.exp(F(x,1500)):.4f} stable_runs={second(x)} layers={[tuple(round(float(v),4) for v in J) for J in layers(x)]}",flush=True)
