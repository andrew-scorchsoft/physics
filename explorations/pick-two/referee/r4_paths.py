"""Referee's rebuild of R4 in 3+1, every link time-like with proper time >= 1, counting ALL links.
F = Z^4 with links (1,0) and (2,+-e_i). Bundle j: worldlines l*(k+1/2)+v_j t, ticking every proper time 1.
Boarding / leaving links join F points and ticks at proper time >= 1. Builds an actual path from Q to U and
checks every link. Upper bound: all links have proper time >= 1, so #links <= T."""
import numpy as np, itertools
rng=np.random.default_rng(3)
tau2=lambda x:x[0]**2-x[1:]@x[1:]
def U4(v): v=np.asarray(v,float); return np.r_[1,v]/np.sqrt(1-v@v)
def Fpath(a,b):
    """F path a->b resting as long as possible; None if out of reach"""
    d=(b-a).astype(int); n=np.abs(d[1:]).sum()
    if d[0]<2*n: return None
    p=[a.copy()]; q=a.astype(int).copy()
    for i in range(3):
        for _ in range(abs(d[1+i])): q=q+np.r_[2,np.eye(3,dtype=int)[i]*np.sign(d[1+i])]; p.append(q.copy())
    for _ in range(d[0]-2*n): q=q+np.r_[1,0,0,0]; p.append(q.copy())
    return p
def nearF(x,sign):   # F point in the past (-1) or future (+1), proper time >= 1, close by
    for r in range(1,9):
        f=np.r_[np.floor(x[0]+sign*r) if sign<0 else np.ceil(x[0]+r),np.round(x[1:])].astype(int)
        d=sign*(f-x)
        if d[0]>0 and tau2(d)>=1: return f
def ride(path,u,l,a):
    v=u[1:]/u[0]; q=path[-1].astype(float); s=0
    while True:                                   # wait until some worldline is in reach
        s+=5; t=q[0]+s; k=np.round((q[1:]-v*t)/l-.5); x0=l*(k+.5)
        n0=int(np.ceil(t/u[0])); tick=np.r_[0,x0]+n0*u; f=nearF(tick,-1)
        seg=Fpath(path[-1].astype(int),f) if f[0]>q[0] else None
        if seg is not None: break
    path+=seg[1:]
    N=max(0,int(a)); 
    for n in range(N+1): path.append(np.r_[0,x0]+(n0+n)*u)
    path.append(nearF(path[-1],1)); return s
def build(uvec,T,us,ls):
    Uev=np.round(T*uvec).astype(int); Q=np.zeros(4,int); S=60+12*sum(ls)
    A=np.array(us).T
    path=[Q]
    # greedy with re-solving, so errors do not build up; keep S e0 back for landing
    order=np.arange(4)
    for i in order:
        rem=Uev-path[-1]-np.r_[S*(1-(i)/8),0,0,0]
        c=np.linalg.lstsq(A[:,order[i:]],rem,rcond=None)[0]; ride(path,us[i],ls[i],max(c[0],0))
    end=Fpath(path[-1].astype(int),Uev)
    if end is None: return None
    path+=end[1:]
    d=np.diff(np.array(path,float),axis=0)
    assert (d[:,0]>0).all() and min(map(tau2,d))>=1-1e-6, "bad link"
    Tt=np.sqrt(tau2(Uev.astype(float))); assert len(d)<=Tt+1e-6
    return len(d)/Tt
def boostto(u,w):   # apply boost taking e0 to u
    g=u[0];b=u[1:];M=np.eye(4);M[0,0]=g;M[0,1:]=M[1:,0]=b;M[1:,1:]+=np.outer(b,b)/(1+g);return M@w
tet=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/3**.5
for speed,dirn in ((.0,[1,0,0]),(.6,[1,1,1]),(.95,[1,1,1]),(.99,[1,2,-3])):
    n=np.array(dirn)/np.linalg.norm(dirn); u=U4(speed*n)
    for eps in (.3,.05):
        us=[boostto(u,np.r_[np.cosh(eps),np.sinh(eps)*t]) for t in tet]; ls=[20,27,33,41]
        print("speed %.2f eps' %.2f 1/cosh %.4f :"%(speed,eps,1/np.cosh(eps)),
          "  ".join("T=%d %s"%(T,(lambda r:"none" if r is None else "%.4f"%r)(build(u,T,us,ls))) for T in (3000,30000,300000)))
u=U4(.99*np.array([1,2,-3])/14**.5); us=[boostto(u,np.r_[np.cosh(.05),np.sinh(.05)*t]) for t in tet]
r=build(u,1500000,us,[20,27,33,41]); print("speed 0.99 eps' 0.05 T=1500000:",r)
