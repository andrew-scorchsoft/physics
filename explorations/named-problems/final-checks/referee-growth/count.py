# N(sigma), delta(sigma) for the L=5 member; and overlap of pasts of boosted points (almost-sure extension); and nearly-parallel fraction
import numpy as np, math
from scipy.special import k1
from scipy.integrate import simpson
from ghat import *
beta=[125/32,-1505/32,1255/8,-1055/4,230,-80]; a=-119/32
R=series([-mpf(x)/mpf(a) for x in beta],2000,1000)
t=np.linspace(0,8,801); r=np.array([float(ev(R,x)) for x in t])
for T in (5,6,7,8):
    m=t<=T; I=simpson(t[m]*r[m]**2,x=t[m]); print("I to tau=%d: %.6f const %.5f"%(T,I,.5*math.sqrt(4*math.pi*I)))
m=(t>=.2)&(t<=3)&(abs(r)>=.02); w=np.where(m,r**2,0); Ic=4*math.pi*simpson(t*w,x=t)
print("cut-offs .2<=tau<=3, |r|>=.02 keep %.4f of the integral"%(Ic/(4*math.pi*I)))
rng=np.random.default_rng(0)
for s in [1,.3,.1,.03,.01]:
    N=4*math.pi*simpson(np.where(t>0,t**2*w*k1(np.maximum(s*t,1e-12))/s,0),x=t)
    # sample P: tau from its marginal, then eta density sinh^2 e^{-s tau cosh}
    d=np.where(t>0,t**2*w*k1(np.maximum(s*t,1e-12))/s,0); n=200000
    tau=rng.choice(t,size=2*n,p=d/d.sum()); E=np.empty(2*n); todo=np.arange(2*n)
    while len(todo):   # E=tau cosh: density p dE e^{-sE}, p<=E : propose Gamma(2)
        e=rng.gamma(2,1/s,len(todo)); T=tau[todo]
        ok=(e>T)&(rng.random(len(todo))<np.sqrt(np.maximum(1-(T/np.maximum(e,1e-9))**2,0))); E[todo[ok]]=e[ok]; todo=todo[~ok]
    p=np.sqrt(E*E-tau*tau); c=rng.uniform(-1,1,n); dot=E[:n]*E[n:]-p[:n]*p[n:]*c
    print("sigma %.2f  sigma^2 N / limit %.4f   delta(Omega=10) %.4f delta(100) %.4f  mean energy*sigma %.3f"%(s,s*s*N/Ic,(dot<10).mean(),(dot<100).mean(),(E*s).mean()))
print("overlap of [0,x] and [0,x'], both proper time 4 in 4D, rapidity gap eta (fraction of volume):")
def pts(T,n):
    o=[]
    while sum(map(len,o))<n:
        q=rng.random((n*6,4))*T; q[:,1:]-=T/2; R_=np.linalg.norm(q[:,1:],axis=1); o.append(q[(R_<q[:,0])&(R_<T-q[:,0])])
    return np.concatenate(o)[:n]
q=pts(4,2000000)
for eta in [0,1,2,3,4,6]:
    X=np.array([4*math.cosh(eta),4*math.sinh(eta),0,0]); d=X-q
    print("  eta",eta,((d[:,0]>0)&(d[:,0]**2>(d[:,1:]**2).sum(1))).mean())
