"""Referee check of Theorem 3, Corollary 7 and Corollary 8 by playing the games on 2, 3 and 4 qubits.
Written from the statement of the game: x, y, M are listed explicitly and a win means agreeing on all of M.
For many strategy pairs (random, and improved by alternating best replies) it compares the true win chance with
   2^-m + (1-2^-m)[nu + (1-nu) avg_P |psi_A psi_B|]          (the proof's bound before Corollary 5)
and, for the same rule used with errors, checks the bound with an arbitrary Pauli error's signs.
"""
import numpy as np, itertools, sys, math
from fractions import Fraction as F
rng=np.random.default_rng(1)
pc=lambda a:bin(a).count('1')

class Setup:
    def __init__(s,n):
        s.n=n; mask=(1<<n)-1
        f=s.f=lambda u,v:(pc((u>>n)&v&mask)+pc((v>>n)&u&mask))&1
        def mul(u,v):   # W(u)W(v)=sign W(u+v) for commuting Hermitian Paulis W(a,b)=i^{a.b}X^aZ^b
            a,b,c,d=u>>n,u&mask,v>>n,v&mask
            e=(pc(a&b)+pc(c&d)+2*pc(b&c)-pc((a^c)&(b^d)))%4
            assert e in(0,2); return 1-e
        s.lev=[{(0,)}]
        for k in range(n):
            new=set()
            for S in s.lev[-1]:
                inS=set(S)
                for v in range(1,4**n):
                    if v not in inS and all(f(v,w)==0 for w in S): new.add(tuple(sorted(inS|{v^w for w in S})))
            s.lev.append(new)
        s.lev=[sorted(l) for l in s.lev]; X=s.X=s.lev[n]; s.N=len(X)
        # reference signs on x, then 2^n answers = characters given by commutation with e
        s.ans=np.zeros((s.N,2**n,4**n),np.int8)
        for i,x in enumerate(X):
            s0={0:1}; gens=[]
            for v in x:
                if v not in s0:
                    gens.append(v); s0.update({v^w:mul(v,w)*t for w,t in list(s0.items())})
            chars=set(); 
            for e in range(4**n):
                c=tuple(s0[v]*(-1)**f(e,v) for v in x)
                if c not in chars: s.ans[i,len(chars),list(x)]=c; chars.add(c)
            assert len(chars)==2**n
        s.member=(s.ans[:,0,:]!=0)

def play(S,m,exact=False,trials=20):
    n=S.n; Ms=S.lev[m]; ix={x:i for i,x in enumerate(S.X)}
    # basis of each M; label of an answer on M = its signs on that basis
    inc=[]; 
    for M in Ms:
        g=[];sp={0}
        for v in M:
            if v not in sp: g.append(v); sp|={v^w for w in sp}
        above=np.where(S.member[:,list(M)].all(1))[0]
        lab=((S.ans[above][:,:,g]<0)*(1<<np.arange(m))).sum(-1)   # above x answers
        inc.append((above,lab))
    k=len(inc[0][0]); A=np.array([a for a,_ in inc]); L=np.array([l for _,l in inc]).astype(int) # (nM,k),(nM,k,2^n)
    if exact:
        r=np.array([[ [len(set(S.X[a])&set(S.X[b]))==2**m for b in row] for a in row] for row in A]) # allowed pairs
        W=r/ r.sum()
    else: W=np.ones((len(Ms),k,k))/(len(Ms)*k*k)
    nM=len(Ms); oh=np.eye(2**m)
    def tables(sa):  # reward to opponent: R[M,j,label]
        la=np.take_along_axis(L,sa[A][:,:,None],2)[:,:,0]
        return np.einsum('mij,mil->mjl',W,oh[la])
    def best(sa):
        R=tables(sa); gain=np.zeros((S.N,2**n))
        g=np.take_along_axis(R,L,2) # nM,k,2^n
        np.add.at(gain,A.ravel(),g.reshape(-1,2**n)); return gain.argmax(1),gain
    def value(sa,sb): return best(sa)[1][np.arange(S.N),sb].sum()
    d=2**n
    def psi(sa): return S.ans[np.arange(S.N),sa].astype(float).sum(0)[1:]/S.member.sum(0)[1]
    nu=(2.0**(-n/2) if exact else float(F(2*(2**(n-1)-2**(n-m)),(2**(n-1)-1)*(2**(n-m)+1))))
    worst=9; top=0; cons=0
    for t in range(trials):
        sa=rng.integers(0,d,S.N); sb=rng.integers(0,d,S.N)
        last=-1
        while True:
            v=value(sa,sb); pa,pb=psi(sa),psi(sb)
            bound=2.0**-m+(1-2.0**-m)*(nu+(1-nu)*np.abs(pa*pb).mean())
            worst=min(worst,bound-v); assert v<=bound+1e-9,(v,bound)
            top=max(top,v)
            if v<=last+1e-12: break
            last=v; cons=max(cons,(pa**2).mean())
            sb,_=best(sa); sa,_=best(sb)
    eps=min(1,math.sqrt(15)*2**(-n/2)*(d+1)/(d-1))
    om=2.0**-m+(1-2.0**-m)*(nu+(1-nu)*eps)
    return top,om,worst

def signed(S,m,trials=6):
    """Corollary 8: E chi_E(P) s^A s^B, for fixed error E, against the same bound; and the tolerant rule's true value for n=2,3"""
    n=S.n; f=S.f; w=1
    wt=lambda e:pc((e>>n)|(e&((1<<n)-1)))
    errs=[e for e in range(4**n) if wt(e)<=1]; K=len(errs); assert K==1+3*n
    Ms=S.lev[m]; nu=float(F(2*(2**(n-1)-2**(n-m)),(2**(n-1)-1)*(2**(n-m)+1)))
    data=[(list(M),np.where(S.member[:,list(M)].all(1))[0]) for M in Ms]
    pats=[{tuple((-1)**f(e,v) for v in M) for e in errs} for M,_ in data]
    slack=9; hi=0
    for t in range(trials):
        sa=rng.integers(0,2**n,S.N); sb=rng.integers(0,2**n,S.N) if t%2 else sa.copy()
        if t>=2:  # consistent players: signs from a fixed product state guess
            tgt=1-2*rng.integers(0,2,4**n); sc=(S.ans*tgt).sum(-1); sa=sc.argmax(1); sb=sa if t%2 else (S.ans*tgt*np.array([(-1)**f(errs[-1],v) for v in range(4**n)])).sum(-1).argmax(1)
        fa=S.ans[np.arange(S.N),sa].astype(int); fb=S.ans[np.arange(S.N),sb].astype(int)
        p=[fa.sum(0)[1:]/S.member.sum(0)[1],fb.sum(0)[1:]/S.member.sum(0)[1]]
        b=2.0**-m+(1-2.0**-m)*(nu+(1-nu)*np.abs(p[0]*p[1]).mean())
        per=dict.fromkeys(errs,0.); tot=0.
        for (M,ab),pt in zip(data,pats):
            r=fa[ab][:,M][:,None,:]*fb[ab][:,M][None]
            for e in errs: per[e]+=(r==np.array([(-1)**f(e,v) for v in M])).all(-1).mean()/len(data)
            tot+=sum((r==np.array(q)).all(-1).mean() for q in pt)/len(data)
        assert max(per.values())<=b+1e-9; assert tot<=sum(per.values())+1e-9<=K*b+1e-6
        slack=min(slack,b-max(per.values())); hi=max(hi,tot)
    return K,slack,hi

if __name__=='__main__':
    for n in (2,3,4):
        S=Setup(n); print(f'n={n}: {S.N} settings x {2**n} answers')
        for m in range(1,n+1):
            top,om,w=play(S,m,trials=20 if n<4 else 3)
            print(f'  m={m}: best win chance found {top:.4f}; bound with own consistency never broken, least slack {w:.2e}; boxed omega {om:.4f}',flush=True)
        if n%2==0:
            top,om,w=play(S,n//2,True,trials=20 if n<4 else 3)
            print(f'  exact half overlap: best {top:.4f}; least slack {w:.2e}; omega with nu=2^-n/2 {om:.4f}')
        if n<4:
            for m in range(1,n+1): print('  Cor 8, t=1, m=%d: K=%d, least slack per error %.2e, tolerant win chance seen %.4f'%((m,)+signed(S,m)))
