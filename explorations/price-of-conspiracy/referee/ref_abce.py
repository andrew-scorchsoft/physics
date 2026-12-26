"""Theorem A by two unrelated optimisations; Theorem E by exact toy; size of D in Theorem D."""
import numpy as np, math, itertools
from scipy.optimize import minimize
rng=np.random.default_rng(3)
det=list(itertools.product(range(2),repeat=4))
M=np.zeros((4,4,16)) # xy, ab, lam
for k,(a0,a1,b0,b1) in enumerate(det):
    for x in(0,1):
        for y in(0,1): M[2*x+y,2*[a0,a1][x]+[b0,b1][y],k]=1
def E(p,mu):
    r=np.ones(16)/16 # EM for min KL
    for _ in range(60000):
        r=r*np.einsum('s,so,sok->k',mu,p/np.maximum(M@r,1e-300),M)
    pl=M@r;return (mu[:,None]*p*np.log2(np.maximum(p,1e-300)/pl)).sum()
def C(p,mu):
    # direct minimisation of I(lam;XY) over q(lam|xy): groups of lam sharing an outcome sum to p
    def split(v):
        v=v.reshape(4,16);q=np.zeros((4,16))
        for s in range(4):
            for o in range(4):
                i=M[s,o]>0;w=np.exp(v[s,i]-v[s,i].max());q[s,i]=p[s,o]*w/w.sum()
        return q
    def I(v):
        q=split(v);b=mu@q
        return (mu[:,None]*q*np.log2(np.maximum(q,1e-300)/np.maximum(b,1e-300))).sum()
    return min(minimize(I,rng.normal(size=64)*.1,method='BFGS',options=dict(maxiter=2000,gtol=1e-9)).fun for _ in range(2))
c=1/math.sqrt(2);p=np.array([[(1+s*(1 if a==b else -1)*c)/4 for a in(0,1) for b in(0,1)] for s in(1,1,1,-1)])
print("CHSH uniform: E,C =",E(p,np.ones(4)/4),C(p,np.ones(4)/4))
for i in range(5):
    p=rng.dirichlet(np.ones(4)*.6,size=4);mu=rng.dirichlet(np.ones(4)*2)
    print("random (signalling allowed) E,C =",E(p,mu),C(p,mu))
# Theorem E exact: random joint q(lam,s), rejection prob K(R|lam,s); alpha=product prob
bad=0
for _ in range(20000):
    q=rng.dirichlet(np.ones(40)*rng.choice([.05,.3,1])).reshape(5,8);pr=q.sum(1)[:,None]*q.sum(0)
    K=rng.random((5,8))**8;al=(pr*K).sum()
    with np.errstate(all='ignore'): i=np.where(q>0,np.log2(q/pr),-np.inf)
    for k in(0,1,2,4): bad+= (q*K*(i<math.log2(1/al)-k)).sum()>2.0**-k*(1+1e-9)
print("Theorem E violations",bad," log2(1e31)=",31*math.log2(10))
# explicit bounds in D
def tau(q):
    s=0;t=1.0;j=0
    while 2*j+1<=q: s+=2/math.pi*t/(2*j+1);t*=(2*j+1)/(2*j+2);j+=1
    return 1-s
for e in(2,3,4,4.3,5,6,8,10,12,16,20):
    D=10.0**e;q=math.ceil(D**.25);eta=D**-.25;dl=D**-.25;l1=dl*D*math.log(2)
    low=D*dl*math.log(2*math.e/dl)-D
    base=math.log2(50*max(D*math.log(2)/(2*eta),1))-math.sqrt(D)/4
    mid=base*l1/2 if base<0 else float('inf')
    cnt=q*math.log2(1+2**math.sqrt(D)) if D<1e6 else q*math.sqrt(D)
    print(f"D=1e{e}: loss bound {(2*eta**.5+tau(q)**.5)**2:.3f}, heuristic true loss {1-(1-2*eta)**2*(1-tau(q)):.3f}, log_d classical bound low {(low+cnt)/D:.3f} mid {(mid+cnt)/D:.3f}")
