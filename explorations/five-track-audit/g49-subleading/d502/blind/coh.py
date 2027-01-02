import sys,time,pickle
from alg import *
import action as ac
from basis import sectors,zero_mons,GR
from flint import fmpq_mat,fmpq,nmod_mat
CO=dict(quad=Fraction(1,2),FI=-1,x2N=2,xnm=-2,lmb=2,lnw=2,gauge=1,sw=1,sb=1,sx=1,sm=1,sn=-1,sc=Fraction(1,2),mn=Fraction(-1,4))
P=ac.pieces()
def S0(FIc=-1,co=CO):
    return add(*[sc(FIc if k=='FI' else co[k],P[k]) for k in P])
S=S0()
assert Delta(S)=={} and brS(S,S)=={}, 'master equation'
ALL=[('e',i) for i in range(len(EV))]+[('o',i) for i in range(len(OD))]
def one(v): return {((v[1],),()):1} if v[0]=='e' else {((),(v[1],)):1}
def gens(S): return {v:brS(S,one(v)) for v in ALL}
def deriv(p,G,odd):
    r=defaultdict(int)
    for (e,o),c in p.items():
        i=0
        while i<len(e):
            v=e[i]; n=e.count(v); rest=e[:i]+e[i+1:]
            for (e1,o1),c1 in G['e',v].items():
                s,oo=omul(o1,o)
                if s: r[(tuple(sorted(rest+e1)),oo)]+=s*c*c1*n
            i+=n
        for j,v in enumerate(o):
            s0=-1 if (odd and j&1) else 1
            for (e1,o1),c1 in G['o',v].items():
                s1,a=omul(o[:j],o1)
                if not s1: continue
                s2,b=omul(a,o[j+1:])
                if s2: r[(tuple(sorted(e+e1)),b)]+=s0*s1*s2*c*c1
    return clean(r)
G0=gens(S0(0)); G1=gens(sc(-1,P['FI'])) # F-degree preserving / raising
GT=gens(S)
gpoly=V('g')
def delta(p,which='all'):
    if which=='d1': return deriv(p,G1,True)
    G=GT if which in('all','cl') else G0
    q=deriv(p,G,True)
    return q if which=='cl' else add(q,sc(-1,mul(gpoly,Delta(p))))
# --- raising operators
def raising():
    R=[]
    E={v:{} for v in ALL}
    for X in ('w','b'): E[VID[X+'1']]=V(X+'0')
    for X in ('ws','bs'): E[VID[X+'0']]=sc(-1,V(X+'1'))
    for X in ('y','l'):
        for A in range(4): E[VID[f'{X}1{A}']]=V(f'{X}0{A}')
    for A in range(4): E[VID[f'ls0{A}']]=sc(-1,V(f'ls1{A}'))
    E[VID['F11']]=sc(2,V('F01')); E[VID['F01']]=V('F00')
    R.append(E)
    for i in range(3):
        E={v:{} for v in ALL}
        for X in 'mn': E[VID[f'{X}{i+1}']]=V(f'{X}{i}')
        for X in ('ms','ns'): E[VID[f'{X}{i}']]=sc(-1,V(f'{X}{i+1}'))
        for a in (0,1):
            E[VID[f'ls{a}{i+1}']]=V(f'ls{a}{i}')
            for X in 'yl': E[VID[f'{X}{a}{i}']]=sc(-1,V(f'{X}{a}{i+1}'))
        for (A,B) in PAIRS:
            def low(A,B): return ac.chi(A,B)
            t=add(sc(-1,low(i+1,B)) if A==i else {}, sc(-1,low(A,i+1)) if B==i else {})
            E[VID[f'x{A}{B}']]=t
            def up(A,B):
                if A==B: return {}
                return V(f'xs{A}{B}') if A<B else sc(-1,V(f'xs{B}{A}'))
            E[VID[f'xs{A}{B}']]=add(up(i,B) if A==i+1 else {}, up(A,i) if B==i+1 else {})
        R.append(E)
    return R
RA=raising()
for E in RA: assert deriv(S,E,False)=={}, 'S0 not invariant'
def q2(c):
    c=Fraction(c); return fmpq(c.numerator,c.denominator)
def nullspace(rows,ncol):
    """rows: list of dict col->val ; exact nullspace as list of dict col->Fraction"""
    if not rows: return [{i:Fraction(1)} for i in range(ncol)]
    M=fmpq_mat(len(rows),ncol)
    for i,r in enumerate(rows):
        for j,v in r.items(): M[i,j]=q2(v)
    R,rk=M.rref(); piv=[]; 
    i=0
    for r in range(rk):
        while R[r,i]==0: i+=1
        piv.append(i); i+=1
    free=[j for j in range(ncol) if j not in set(piv)]
    out=[]
    for f in free:
        d={f:Fraction(1)}
        for r,pc in enumerate(piv):
            v=R[r,f]
            if v!=0: d[pc]=Fraction(-int(v.p),int(v.q))
        out.append(d)
    return out
def rank(rows,ncol=None):
    cols={}
    for r in rows:
        for k in r: cols.setdefault(k,len(cols))
    if not cols: return 0
    M=fmpq_mat(len(rows),len(cols))
    for i,r in enumerate(rows):
        for k,v in r.items(): M[i,cols[k]]=q2(v)
    return M.rank()
def rankp(rows,p):
    cols={}
    for r in rows:
        for k in r: cols.setdefault(k,len(cols))
    if not cols: return 0
    M=nmod_mat(len(rows),len(cols),p)
    for i,r in enumerate(rows):
        for k,v in r.items():
            v=Fraction(v); M[i,cols[k]]=(v.numerator*pow(v.denominator,-1,p))%p
    return M.rank()
FI_=GR.index('F')
def invariants(W2,gh):
    """list of (sector, poly)"""
    out=[]
    for s in sectors(W2,gh):
        ms=zero_mons(s)
        if not ms: continue
        idx={m:i for i,m in enumerate(ms)}; assert len(idx)==len(ms)
        rows={}
        for ei,E in enumerate(RA):
            for m,i in idx.items():
                for k,v in deriv({m:1},E,False).items(): rows.setdefault((ei,k),{})[i]=v
        for n in nullspace(list(rows.values()),len(ms)): out.append((s,{ms[i]:v for i,v in n.items()}))
    return out
def comb(vec,B):
    return add(*[sc(v,B[i]) for i,v in vec.items()])
def kernel(images):
    """nullspace of map basis i -> images[i]"""
    rows={}
    for i,p in enumerate(images):
        for k,v in p.items(): rows.setdefault(k,{})[i]=v
    return nullspace(list(rows.values()),len(images))

import random
_h={}
def compress(images,nb=None):
    """random integer projection of the target space (keeps rank generically); kernels are re-verified exactly"""
    nb=nb or len(images)+40; out=[]
    for p in images:
        r=defaultdict(Fraction)
        for k,v in p.items():
            if k not in _h: _h[k]=[(random.Random(str(k)+str(j)).random(),random.Random(str(k)+'c'+str(j)).randint(1,97)) for j in range(3)]
            for u,c in _h[k]: r[int(u*nb)]+=v*c
        out.append({k:v for k,v in r.items() if v})
    return out
rank_full=rank; kernel_full=kernel
def rank(images,ncol=None): return rank_full(compress(images)) if images else 0
def kernel(images):
    K=kernel_full(compress(images))
    for v in K: assert comb(v,images)=={}, 'projected kernel not exact'
    return K
