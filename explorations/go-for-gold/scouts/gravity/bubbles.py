"""Random attack on the CTC conjecture of arXiv:1709.03985 (abelian case):
   'no closed timelike curves  <=>  bubble-equation matrix M positive definite'.
Fluxes P[I][a]=k^I_a/q_a (Pi_ab = P_b-P_a), l_I=1.  Solve the linear bubble equations for the 2-fluxes."""
import numpy as np, sys
def setup(q,X,P0,P1,l=(1,1,1)):
    n=len(q); r=np.linalg.norm(X[:,None]-X[None],axis=2); np.fill_diagonal(r,1)
    qq=np.outer(q,q); D0=P0[None]-P0[:,None]; D1=P1[None]-P1[:,None]
    al=qq/r*(D0*D1-l[2]*r); np.fill_diagonal(al,0)
    be=(qq*(l[0]*D0+l[1]*D1)).sum(1)
    M2=(al-np.diag(al.sum(1)))[1:,1:]
    x=np.linalg.solve(M2,be[1:]); P2=np.concatenate([[0],x])
    return r,qq,P2,M2
def mat(q,r,A,B,l):
    qq=np.outer(q,q); al=qq/r*((A[None]-A[:,None])*(B[None]-B[:,None])-l*r); np.fill_diagonal(al,0)
    return (al-np.diag(al.sum(1)))[1:,1:]
def fields(q,X,P,pts,l=(1,1,1)):
    ra=np.linalg.norm(pts[:,None]-X[None],axis=2); h=1/ra
    K=[h@(q*P[I]) for I in range(3)]; V=h@q
    k=[q*P[I] for I in range(3)]
    L=[l[I]-h@(k[(I+1)%3]*k[(I+2)%3]/q) for I in range(3)]
    m0=-0.5*sum(l[I]*k[I].sum() for I in range(3))
    M=m0+0.5*h@(k[0]*k[1]*k[2]/q**2)
    ZV=[K[(I+1)%3]*K[(I+2)%3]+L[I]*V for I in range(3)]
    # muV^2 = K0K1K2/V + K.L/2 *... multiply out:  mu V^2 = K0K1K2/V+ V(K.L)/2 + M V^2
    # I4 = Z0Z1Z2V - mu^2V^2 = polynomial form (regular at V=0)
    KL=sum(K[I]*L[I] for I in range(3)); K3=K[0]*K[1]*K[2]
    I4=-M**2*V**2-2*M*K3-M*V*KL-0.25*KL**2+V*L[0]*L[1]*L[2]+sum(K[(I+1)%3]*K[(I+2)%3]*L[(I+1)%3]*L[(I+2)%3] for I in range(3))
    return np.array(ZV),I4,ra,V
def points(X,rng,N=4000):
    n=len(X); s=np.max(np.linalg.norm(X-X.mean(0),axis=1)); out=[]
    d=rng.normal(size=(N,3)); d/=np.linalg.norm(d,axis=1)[:,None]
    out.append(X.mean(0)+d*(s*10**rng.uniform(-2,2,N))[:,None])
    for c in X:
        d=rng.normal(size=(N,3)); d/=np.linalg.norm(d,axis=1)[:,None]
        out.append(c+d*(s*10**rng.uniform(-5,1,N))[:,None])
    for a in range(n):
        for b in range(a): t=rng.uniform(-.5,1.5,300)[:,None]; out.append(X[a]*t+X[b]*(1-t))
    return np.vstack(out)
if __name__=="__main__":
    rng=np.random.default_rng(int(sys.argv[1])); n=int(sys.argv[2]); N=int(sys.argv[3]); mode=sys.argv[4]
    from collections import Counter
    C=Counter(); ex={}
    for t in range(N):
        q=rng.integers(-4,5,n).astype(float); q[-1]=1-q[:-1].sum()
        if (q==0).any() or abs(q[-1])>8: continue
        X=rng.normal(size=(n,3))*10**rng.uniform(-2,1)
        if mode=="wide": X*=10**rng.uniform(-1,1,(n,1))
        P0=rng.normal(size=n); P1=(P0+rng.normal(size=n)*0.3 if rng.random()<.6 else rng.normal(size=n))
        try: r,qq,P2,M2=setup(q,X,P0,P1)
        except np.linalg.LinAlgError: continue
        P=[P0,P1,P2]
        e=[np.linalg.eigvalsh(mat(q,r,P[(i+1)%3],P[(i+2)%3],1)).min() for i in range(3)]
        pd=tuple(x>1e-9 for x in e)
        ZV,I4,ra,V=fields(q,X,P,points(X,rng,600))
        sc=(1/ra.min(1))
        bad=(ZV<-1e-7*sc**1).any(); badI=(I4<-1e-7*sc**3).any()
        key=(pd,"Zneg" if bad else "Zok","I4neg" if badI else "I4ok"); C[key]+=1
        ex.setdefault(key,[]).append((q,X,P,e))
    for k,v in sorted(C.items(),key=lambda z:-z[1]): print(k,v)
    import pickle; pickle.dump({k:v[:200] for k,v in ex.items()},open(sys.argv[5],"wb"))
