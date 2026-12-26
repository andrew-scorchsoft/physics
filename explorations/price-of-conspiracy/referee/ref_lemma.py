"""Independent check of the sign-product Lemma. Recursion (Plackett):
dF/dK_ts = (2/pi)/sqrt(1-r^2) * F_{l-2}(correlations given x_t=x_s=0), along I+tau*K."""
import numpy as np, itertools, math
rng=np.random.default_rng(1)
def F(R,n):
    # R: (...,l,l) correlation matrices; returns E prod sgn
    l=R.shape[-1]
    if l==0: return np.ones(R.shape[:-2])
    if l==2: return 2/np.pi*np.arcsin(R[...,0,1])
    x,w=np.polynomial.legendre.leggauss(n); x=(x+1)/2; w=w/2
    K=R-np.eye(l); out=0
    Rt=np.eye(l)+x[:,None,None]*K[...,None,:,:]
    for t,s in itertools.combinations(range(l),2):
        o=[i for i in range(l) if i not in(t,s)]
        r=Rt[...,t,s]; B=Rt[...,o,:][...,[t,s]]
        P=np.linalg.inv(Rt[...,[t,s],:][...,[t,s]])
        C=Rt[...,o,:][...,o]-B@P@np.swapaxes(B,-1,-2)
        d=np.sqrt(np.einsum('...ii->...i',C)); C=C/d[...,None]/d[...,None,:]
        out=out+(K[...,None,t,s]*2/np.pi/np.sqrt(1-r*r)*F(C,n)*w).sum(-1)
    return out
# sanity against Monte Carlo with big correlations
A=rng.normal(size=(4,6));C=A@A.T;d=np.sqrt(np.diag(C));C=C/d/d[:,None]
X=rng.normal(size=(4_000_000,4))@np.linalg.cholesky(C).T
print("MC check l=4",np.sign(X).prod(1).mean(),"+-0.0005  recursion",F(C,20),F(C,30))
for l in (2,4,6,8):
    worst=0;w2=0
    for frac in (1,.3,.03,1e-3):
        eps=frac/(8*math.e*l); n={2:1,4:12,6:8,8:5}[l]
        for trial in range({2:200,4:200,6:60,8:4}[l]):
            S=rng.choice([-1,1],size=(l,l)) if trial%3==0 else np.ones((l,l)) if trial%3==1 else rng.uniform(-1,1,(l,l))
            K=np.triu(S,1)*eps;K=K+K.T
            v=abs(F(np.eye(l)+K,n)); b=(50*eps*l)**(l/2)
            worst=max(worst,v/b); w2=max(w2,v/(2*eps*l/np.pi)**(l/2))
    print(f"l={l}: worst |E|/bound = {worst:.3g}; bound at the edge of the hypothesis = {(50/(8*math.e))**(l/2):.3g}")
# each constant in the proof
for l in range(1,400):
    k=math.ceil(l/2)
    assert sum(math.log(l+2*j) for j in range(k))<=k*math.log(2*l)+1e-12
    assert math.lgamma(k+1)>=k*math.log(l/(2*math.e))
print("(16/7)*8e =",16/7*8*math.e, " max exponent",2/(8*math.e))
