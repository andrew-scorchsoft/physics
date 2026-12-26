"""Direct simulation: n Bell pairs, Alice measures x, Bob the transposes of y. Also with one Pauli error, and the Theorem G shift."""
import numpy as np, itertools
from stab import *
rng=np.random.default_rng(0)
def run(n,ms,sample=None,err=0):
    d=2**n; L=isotropic(n,n); ch=[characters(S,n) for S in L]
    PA=[[proj(s,n) for s in c] for c in ch]
    PB=[[sum(v*mat(p,n).T for p,v in s.items())/len(s) for s in c] for c in ch]
    bell=np.eye(d)/d**.5   # psi_{ij}
    pairs=list(itertools.product(range(len(L)),repeat=2)) if sample is None else rng.integers(len(L),size=(sample,2))
    worst={m:1. for m in ms}; norm=[]
    errs=[0]
    if err: errs=[p for p in range(1,4**n) if sum(((p>>i)|(p>>(n+i)))&1 for i in range(n))<=err]
    for x,y in pairs:
        E=errs[rng.integers(len(errs))]; psi=mat(E,n)@bell  # error on Alice's halves
        pr=np.array([[np.linalg.norm(a@psi@b.T)**2 for b in PB[y]] for a in PA[x]]); norm.append(pr.sum())
        I=L[x]&L[y]
        for m in ms:
            for M in {g for g in isub(I,m)}:
                w=sum(pr[a,b] for a in range(d) for b in range(d) if all(ch[x][a][p]*ch[y][b][p]==(-1)**symp(E,p,n) for p in M))
                worst[m]=min(worst[m],w)
    print('n',n,'errors<=',err,'worst win prob over (x,y,M):',worst,'normalisation',min(norm),max(norm),flush=True)
def isub(S,m):
    cur={frozenset([0])}
    for _ in range(m): cur={T|frozenset(p^q for q in T) for T in cur for p in S if p not in T}
    return cur
run(2,[1,2]); run(3,[1,2,3],sample=1500); run(2,[1,2],err=1); run(3,[1,2,3],sample=800,err=1)
# Theorem G: 3 parties, N copies of GHZ, d=2^N, literal state; arbitrary u,z
N=3;d=8; H=np.array([[(-1)**pc(a&t) for t in range(d)] for a in range(d)])
u=rng.choice([1,-1],d); z=rng.choice([1,-1],d)
psi=np.zeros((d,d,d)); psi[range(d),range(d),range(d)]=d**-.5
UA=u*H/d**.5; UB=u*z*H/d**.5; UC=H/d**.5
p=np.einsum('at,bs,cr,tsr->abc',UA,UB,UC,psi)**2
zh=(H@z)/d
q=np.zeros(d)   # distribution of label c with u_A v_B chi_kappa = z chi_c
for a,b,k in itertools.product(range(d),repeat=3):
    prod=u*H[a]*u*z*H[b]*H[k]*z; c=[c for c in range(d) if (H[c]==prod).all()][0]; q[c]+=p[a,b,k]
print('Theorem G shift: max |q(c)-zhat(c)^2| =',abs(q-zh**2).max())
