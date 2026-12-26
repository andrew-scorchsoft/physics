# random built clouds (dmu>=dx): integrate B and check B<=beta, and u>=1 on last approach to v*
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
rng=np.random.default_rng(5)
f=lambda x,y:[y[0]*(y[1]-1),y[1]*(3-y[0]-y[1])]
v0=1e-8
s=solve_ivp(f,[0,14],[v0,3-.6*v0],rtol=1e-12,atol=1e-14,events=lambda x,y:y[1]-1)
i=np.argmax(np.diff(s.y[0])<0);U=CubicSpline(s.y[0][:i],s.y[1][:i])
H=lambda v:5.5181-3.9658*v+.9915*v**2-.2063*v**3+.0366*v**4
vs=2.4345030678781
worst=-9;hits=0;bad=0
for t in range(1500):
    K=rng.integers(1,4);xc=rng.uniform(-1,9,K);h=rng.exponential(8,K)*rng.integers(0,2,K);wd=rng.uniform(.05,1.5,K)
    mu=lambda x:1+sum(h*np.exp(-((x-xc)/wd)**2))
    F=lambda x,y:[y[0]*(y[1]-1),y[1]*(3-y[1]-y[0]*mu(x)),y[2]*(6-y[1])-4*y[1]*y[0]-y[2]**2/y[1]]
    e1=lambda x,y:y[2];e1.terminal=True;e1.direction=-1
    e2=lambda x,y:y[0]-vs;e2.terminal=True
    vi=1e-5
    r=solve_ivp(F,[0,30],[vi,3-.6*vi,9-vi*0],rtol=1e-8,atol=1e-11,events=[e1,e2],max_step=.05)
    v,u,B=r.y;ok=(v>1e-3)&(v<vs-1e-6);v,u,B=v[ok],u[ok],B[ok];w=U(v)-u
    b=U(v)*(2*U(v)-v)/(U(v)-1)+(2*U(v)-v)/H(v)*w
    worst=max(worst,(B-b).max())
    # claim: v>2 and u<1 => u stays <1 while v>2
    z=(v>2)
    for j in range(len(v)-1):
        if z[j] and z[j+1] and u[j]<1 and u[j+1]>=1: bad+=1
    hits+=len(r.t_events[1])
print('max(B-beta)',worst,'reached v* with B>0:',hits,'u recrossing 1 at v>2:',bad)
