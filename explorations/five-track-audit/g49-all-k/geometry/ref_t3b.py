"""k=4 bulk integral, own code: 12-dim MC, mixture over all 15 labelled Jacobi trees, U(2) not used."""
from ref_euler import *;import sys,time
T=float(sys.argv[1]);seed=int(sys.argv[2]);rng=np.random.default_rng(seed);lam=1.4
f=lambda r2: 6/np.pi**2/lam**4*(1+r2/lam**2)**-4
sq=lambda a:(np.abs(a)**2).sum()
def samp():
    g=rng.normal(size=2)+1j*rng.normal(size=2);g/=np.linalg.norm(g);b=rng.beta(2,2);return lam*np.sqrt(b/(1-b))*g
T1=[(a,b,c,d) for a,b,c,d in itertools.permutations(range(4)) if a<b]      # ((ab)c)d : 12
T2=[(0,1,2,3),(0,2,1,3),(0,3,1,2)]                                           # (ab)(cd) : 3
# orthonormal measure = J d^4u d^4v d^4w ; reduced masses: type1: (1/2)^2(2/3)^2(3/4)^2 ; type2: (1/2)^2(1/2)^2(1)^2
J1=(1/2*2/3*3/4)**2;J2=(1/2*1/2*1.)**2
def pdf(q):   # w.r.t. orthonormal measure
    p=0
    for a,b,c,d in T1: p+=f(sq(q[b]-q[a]))*f(sq(q[c]-(q[a]+q[b])/2))*f(sq(q[d]-(q[a]+q[b]+q[c])/3))/J1
    for a,b,c,d in T2: p+=f(sq(q[b]-q[a]))*f(sq(q[d]-q[c]))*f(sq((q[a]+q[b]-q[c]-q[d])/2))/J2
    return p/15
t0=time.time();v=[];fail=0
while time.time()-t0<T:
    i=rng.integers(15);q=np.zeros((4,2),complex);u,w1,w2=samp(),samp(),samp()
    if i<12:
        a,b,c,d=T1[i];q[b]=q[a]+u;q[c]=(q[a]+q[b])/2+w1;q[d]=(q[a]+q[b]+q[c])/3+w2
    else:
        a,b,c,d=T2[i-12];q[a]=-u/2;q[b]=u/2;q[c]=w2-w1/2;q[d]=w2+w1/2
    q-=q.mean(0)
    try: d_=density(q)
    except Exception: fail+=1;continue
    v.append(d_/24/pdf(q))
v=np.array(v);np.save(f'k4_{seed}.npy',v);print('k=4 N',len(v),'fail',fail,'mean',v.mean(),'+-',v.std()/np.sqrt(len(v)),'max',np.abs(v).max())
