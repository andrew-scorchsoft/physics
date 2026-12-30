"""8 supercharges, the other 23 Niemeier lattices.  By the flip lemma (MAX.md) every heterotic T^4 point with a symmetry g, right angles (1/M,1/M) and
no neutral massless root states comes from (Niemeier N, g in O(N), M) with no root of N orthogonal to V_M + V_1 (Phi_M part plus fixed part;
a root that touches V_1 is charged under a surviving gauge field, so it does not help neutral circle momentum).  We list all spectra allowed by the
root condition (exact for each component; permutations restricted to the listed cycle types; glue-code consistency NOT imposed, so this is an upper bound)."""
import numpy as np, itertools, sys, random
from math import gcd, lcm
from fractions import Fraction as F
from collections import Counter
from conway8 import analyse, phi
def spec_cycle(l,sg):   # x^l=sg : multiset of angles
    return Counter((F(i,l) if sg==1 else F(2*i+1,2*l)) for i in range(l))
def conj(M): return [F(i,M) for i in range(M) if gcd(i,M)==1] if M>1 else [F(0)]
def cyc_ok(l,sg,M):      # signed cycle x^l=sg; returns (ok inside, projection norm of one e_i) onto V_M+V_1
    sp=[a for a in spec_cycle(l,sg) if a.denominator==M or a==0]
    p=lambda D:sum(np.cos(2*np.pi*float(a)*D) for a in sp)/l
    return sp,p
def goodcyc(n,M,signs,both):  # cycles usable: list of (l,sg); both: roots e_i+e_j too
    out=[]
    for l in range(1,n+1):
        for sg in signs(l):
            sp,p=cyc_ok(l,sg,M)
            if p(0)<1e-9: continue
            if all(abs(p(0)-p(D))>1e-9 and (not both or abs(p(0)+p(D))>1e-9) for D in range(1,l)): out.append((l,sg))
    return out
def fill(n,cyc,i=0):
    if n==0: yield ();return
    if i==len(cyc): return
    l=cyc[i][0]
    for m in range(n//l,-1,-1):
        for r in fill(n-m*l,cyc,i+1): yield (cyc[i],)*m+r
def collect(n,M,signs,both,A):
    out=set();cyc=goodcyc(n,M,signs,both);dead=[None]+[(1,sg) for sg in signs(1) if cyc_ok(1,sg,M)[1](0)<1e-9]
    for d in dead:
        for f in fill(n-(d is not None),cyc):
            sp=Counter()
            for c_ in f+((d,) if d else ()): sp+=spec_cycle(*c_)
            if A is not None: sp[A]-=1;sp=+sp
            out.add((M,tuple(sorted(sp.items()))))
    return out
def optA(n):
    out=set()
    for M in range(1,2*n+3):
        out|=collect(n+1,M,lambda l:(1,),False,F(0))                      # Weyl part
        out|=collect(n+1,M,lambda l:((-1)**l,),False,F(1,2))              # minus a permutation: x^l=(-1)^l
    return out
def optD(n):
    out=set()
    for M in range(1,2*n+1): out|=collect(n,M,lambda l:(1,-1),True,None)
    return out
def E8roots():
    R=[]
    for i in range(8):
        for j in range(i):
            for a in(2,-2):
                for b in(2,-2): v=[0]*8;v[i]=a;v[j]=b;R.append(v)
    for s in itertools.product((1,-1),repeat=8):
        if np.prod(s)==1:R.append(list(s))
    return np.array(R)/2.0
def rootsets():
    R=E8roots();E8=R
    E7=np.array([r for r in R if abs(r@R[-1])<1e-9]);a=R[-1];b=next(r for r in R if abs(r@a+1)<1e-9)
    E6=np.array([r for r in R if abs(r@a)<1e-9 and abs(r@b)<1e-9])
    D4=np.array([r for r in R if abs(r[:4]).sum()<1e-9 and np.allclose(np.abs(r[4:]).sum(),2) and np.allclose(abs(r).max(),1)])
    return {'E8':E8,'E7':E7,'E6':E6,'D4':D4}
def optE(name,tries,rng):
    R=rootsets()[name];r=int(name[1:]);out={};U,s_,_=np.linalg.svd(R.T);Q=U[:,:r];X=R@Q     # roots in r-dim
    refl=[np.eye(r)-np.outer(x,x) for x in X[rng.permutation(len(X))]]
    extra=[-np.eye(r)]
    if name=='D4':          # triality/outer automorphisms: reflections in short vectors (norm 1 weights)
        W=[(x+y)/2 for x in X for y in X if abs(x@y)<1e-9];extra+=[np.eye(r)-2*np.outer(w,w) for w in W[:200]]
    P=np.eye(r);cnt=Counter()
    def elems(P):            # the element and all its powers (reaches small classes)
        yield P
        Z=P@P
        for _ in range(28): yield Z;Z=Z@P
    def stream():
        nonlocal P
        yield np.eye(r)
        for it in range(tries):
            P=P@refl[rng.integers(len(refl))]
            if rng.random()<.3: P=P@extra[rng.integers(len(extra))]
            if it%50==0: u,_,v=np.linalg.svd(P);P=u@v
            if it%25==0: yield from elems(P)
            else: yield P
    for Pq in stream():
        w,V=np.linalg.eig(Pq);ang=[F(float(a)).limit_denominator(60)%1 for a in np.angle(w)/(2*np.pi)]
        key=tuple(sorted(Counter(ang).items()))
        for M in {a.denominator for a in ang}|{1}:
            if out.get((M,key)) or cnt[(M,key)]>60: continue   # classes with equal spectra can differ: keep trying
            cnt[(M,key)]+=1
            cs=set(conj(M))|{F(0)};pr=np.zeros(len(X))
            for c in cs:
                idx=[i for i,a in enumerate(ang) if a==c];q,_=np.linalg.qr(V[:,idx]);pr+=(np.abs(X@q.conj())**2).sum(axis=1)
            out[(M,key)]=pr.min()>1e-6
    print(name,'distinct spectra',len({k[1] for k in out}));return {k for k,v in out.items() if v}
rng=np.random.default_rng(1);opts={}
for nme,t in (('E8',60000),('E7',30000),('E6',20000),('D4',20000)): opts[nme]=optE(nme,t,rng)
def opt(R):
    if R not in opts: opts[R]=optA(int(R[1:])) if R[0]=='A' else optD(int(R[1:]))
    return opts[R]
def parts(n,mx=None):
    mx=mx or n
    if n==0: yield ();return
    for i in range(min(n,mx),0,-1):
        for p in parts(n-i,i): yield (i,)+p
c=lambda s:tuple(sorted([int(a) for a in s.split()],reverse=True))
def ex(d): return tuple(sorted([a for a,m in d.items() for _ in range(m)],reverse=True))
M24=[ex(d) for d in ({1:24},{1:8,2:8},{1:6,3:6},{1:4,2:2,4:4},{1:4,5:4},{1:2,2:2,3:2,6:2},{1:3,7:3},{1:2,2:1,4:1,8:2},{1:2,11:2},{1:1,2:1,7:1,14:1},{1:1,3:1,5:1,15:1},{2:12},{3:8},{4:6},{2:4,4:4},{6:4},{2:2,10:2},{2:1,4:1,6:1,12:1},{12:2},{3:1,21:1},{1:1,23:1})]
M12=[ex(d) for d in ({1:12},{2:6},{1:4,2:4},{1:3,3:3},{3:4},{2:2,4:2},{1:4,4:2},{1:2,5:2},{6:2},{1:1,2:1,3:1,6:1},{4:1,8:1},{1:2,2:1,8:1},{2:1,10:1},{1:1,11:1})]
AGL=[ex(d) for d in ({1:8},{2:4},{1:4,2:2},{1:2,3:2},{2:1,6:1},{4:2},{1:2,2:1,4:1},{1:1,7:1})]
P5=[ex(d) for d in ({1:6},{1:2,2:2},{2:3},{3:2},{1:2,4:1},{1:1,5:1},{6:1})]
Nie=[('A1',24,M24),('A2',12,M12),('A3',8,AGL),('A4',6,P5),('A6',4,None),('A8',3,None),('A12',2,None),('A24',1,None),('D4',6,None),('D6',4,None),('D8',3,None),('D12',2,None),('D24',1,None),('E6',4,None),('E8',3,None)]
mixed=[[('A5',4),('D4',1)],[('A7',2),('D5',2)],[('A9',2),('D6',1)],[('A11',1),('D7',1),('E6',1)],[('A15',1),('D9',1)],[('A17',1),('E7',1)],[('D10',1),('E7',2)],[('D16',1),('E8',1)]]
allN=[[(R,n,p or list(parts(n)))] for R,n,p in Nie]+[[(R,n,list(parts(n))) for R,n in mm] for mm in mixed]
best=[]
def orbit_opts(R,n,M):          # n copies permuted cyclically, return map h
    Mp=M//gcd(M,n);res=set()
    for M1,sp in opt(R):
        if M1 not in (Mp,1): continue
        s=Counter()
        for a,m in sp:
            for i in range(n): s[((a+i)/n)%1]+=m
        res.add(tuple(sorted(s.items())))
    return res
for comp in allN:
    lab='+'.join(f'{R}^{n}' for R,n,_ in comp);loc=[]
    for M in range(2,67):
        if phi(M)>12: continue
        tot={()}
        states=None
        for R,n,ps in comp:
            new=set()
            for p in ps:
                st={frozenset()}
                cur={():1};lst=[orbit_opts(R,l,M) for l in p]
                if any(not x for x in lst): continue
                acc={tuple()}
                for x in lst:
                    acc={tuple(sorted((Counter(dict(a))+Counter(dict(b))).items())) for a in acc for b in x}
                    if len(acc)>20000: acc=set(list(acc)[:20000]);print('cut',lab,M)
                new|=acc
            states=new if states is None else {tuple(sorted((Counter(dict(a))+Counter(dict(b))).items())) for a in states for b in new}
        for s in states or ():
            d=dict(s);e={}
            for a,m in d.items(): e[a.denominator]=m
            assert sum(d.values())==24,(lab,sum(d.values()))
            if e.get(M,0)<(2 if M>2 else 4): continue
            N,k,f=analyse(e,M);loc.append((k,N,str(f),M,dict(sorted(e.items()))))
    loc.sort(key=lambda r:(-r[0],-r[1]));print(lab,len(loc),'largest:',loc[:2],flush=True);best+=[(x[0],lab,x) for x in loc]
best.sort(key=lambda r:-r[0]);print('OVERALL',best[:6])
