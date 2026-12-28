from pauli import *
import itertools, math
rng=np.random.default_rng(1)
perms=list(itertools.permutations(range(4)))
def cycles(p):
    seen=set(); cs=[]
    for i in range(4):
        if i in seen: continue
        j=i; l=0
        while j not in seen: seen.add(j); j=p[j]; l+=1
        cs.append(l)
    return cs
CYC=[cycles(p) for p in perms]
def trPi(B):  # tr(Pi B^{\otimes4})
    pw={k:np.trace(np.linalg.matrix_power(B,k)) for k in range(1,5)}
    return sum(np.prod([pw[c] for c in cs]) for cs in CYC)/24
for n in [1,2,3]:
    d=2**n
    states=[]
    for sp in lagrangians(n): states+=eigenstates(sp,n)
    Ps=[pmat(v,n) for v in range(4**n)]
    a=24/(d*(d+1)*(d+2)*(d+4)); b=6/((d+1)*(d+2)*(d+4))
    worst=0
    for trial in range(5):
        G=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)); B=(G+G.conj().T)/2
        if trial%2==0: B=B-np.trace(B)/d*np.eye(d)
        lhs=np.mean([np.real(s.conj()@B@s)**4 for s in states])
        rhs=a*trPi(B)+b*sum(trPi(P@B) for P in Ps)/d**2
        worst=max(worst,abs(lhs-rhs.real)/abs(lhs))
    # also A2 bound check with traceless B
    ratios=[]
    for trial in range(200):
        beta=rng.standard_cauchy(4**n-1) if trial%2 else rng.normal(size=4**n-1)
        if trial%3==0: beta[rng.random(4**n-1)<0.8]=0
        B=sum(beta[i]*Ps[i+1] for i in range(4**n-1))
        lhs=np.mean([np.real(s.conj()@B@s)**4 for s in states])
        rhs=14/d**2*np.sum(beta**2)**2+np.sum(beta**4)/d
        ratios.append(lhs/rhs)
    print(n,len(states),"rel err ZKGG formula",worst,"A2 max ratio",max(ratios))
