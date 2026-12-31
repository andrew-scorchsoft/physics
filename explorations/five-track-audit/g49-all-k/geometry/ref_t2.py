"""k=3 bulk integral, own code: U(2)-reduced 4-dim QMC, three Jacobi channels."""
from ref_euler import *;import sys,time
from scipy.stats import qmc
mode=sys.argv[1];T=float(sys.argv[2]);seed=int(sys.argv[3])
lam=1.0
f=lambda r2: 6/np.pi**2/lam**4*(1+r2/lam**2)**-4     # normalised on R^4
eng=qmc.Sobol(4,seed=seed);U=eng.random(2**15)
from scipy.special import betaincinv
def rad(u): b=betaincinv(2,2,u);return lam*np.sqrt(b/(1-b))
t0=time.time();v=[]
sq=lambda a:(np.abs(a)**2).sum()
# sample v uniformly on S^3 direction: |v1|^2=c, |b|^2=1-c with c uniform
for u in U:
    r=rad(u[0]);s=rad(u[1]);c=u[2];ph=2*np.pi*u[3]
    q=np.zeros((3,2),complex);q[1]=[r,0];q[2]=q[1]/2+s*np.array([np.sqrt(c)*np.exp(1j*ph),np.sqrt(1-c)]);q-=q.mean(0)
    pd=np.mean([f(sq(q[b]-q[a]))*f(sq(q[c_]-(q[a]+q[b])/2)) for a,b,c_ in ((0,1,2),(1,2,0),(2,0,1))])
    # orthonormal measure = (1/2)^2 (2/3)^2 d4u d4v ; /3!
    # symmetric integrand: sampling channel 1 only of mixture pdf is NOT unbiased unless density symmetric; density is S3-symmetric so ok
    try: d=density(q,mode)
    except Exception: d=0;print('fail',q)
    v.append(d*(1/9)/6/pd)
    if time.time()-t0>T: break
v=np.array(v);n=len(v);b=[x.mean() for x in np.array_split(v,8)]
print('k=3',mode,'N',n,'mean',v.mean(),'+-(8 blocks)',np.std(b)/np.sqrt(7),'iid err',v.std()/np.sqrt(n),'min/max',v.min(),v.max())
