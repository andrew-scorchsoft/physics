"""Enlarged complex.  Light part: a2 engine, shifted fields x=chi_true-phi, l=lambda_true-psi, c=c_true-c3, D on-shell.
External differential: sC=gg phi, s phi = g psi, s psi = F g, sF=0."""
from srcs import *
import coh, action as ac, random
from coh import *
from flint import nmod_mat
P0=2147483629
E0={('e',i):{} for i in range(len(EV))}; E0.update({('o',i):{} for i in range(len(OD))})
GT=dict(E0); GT.update(coh.GT)
ALLV=list(E0)
SUB={}
for A,B in PAIRS: SUB[VID[f'x{A}{B}']]=V(f'p{A}{B}')
for a in (0,1):
  for A in range(4): SUB[VID[f'l{a}{A}']]=V(f'q{a}{A}')
SUB[VID['c']]=V('C')
def subst(p,M):
    """algebra homomorphism (parity preserving)"""
    r={}
    for (e,o),c in p.items():
        t={((),()):c}
        for i in e: t=mul(t,M.get(('e',i)) or {((i,),()):1})
        for i in o: t=mul(t,M.get(('o',i)) or {((),(i,)):1})
        r=add(r,t)
    return r
LAM=[VID[f'l{a}{A}'] for a in (0,1) for A in range(4)]
Fid={VID[n][1] for n in('F00','F01','F11')}
for v,w in SUB.items():
    img=coh.GT[v]; (k,i)=next(iter(w)); wid=('e',k[0]) if k else ('o',i[0])
    if v in LAM: img=sc(-1,{m:c for m,c in img.items() if any(x in Fid for x in m[0])})
    GT[wid]=subst(img,SUB)
for v in ALLV: assert deriv(GT[v],GT,True)=={}, ('s^2',v)
# raising
for EE in RA:
    for v in ALLV: EE.setdefault(v,{})
    for v,w in SUB.items():
        (k,i)=next(iter(w)); wid=('e',k[0]) if k else ('o',i[0]); EE[wid]=subst(EE[v],SUB)
    # s commutes with raising: 
    for v in ALLV: assert add(deriv(GT[v],EE,False),sc(-1,deriv(EE[v],GT,True)))=={}
gp=V('g')
def d(p): return add(deriv(p,GT,True),sc(-1,mul(gp,Delta(p))))
ND=('w','b','m','n'); 
def isnd(n): return n[0] in 'wbmn'
def issrc(n): return n[0] in 'pqFC'
TRUE={}   # x -> x_true - phi etc
for v,w in SUB.items(): TRUE[v]=add({((v[1],),()):1} if v[0]=='e' else {((),(v[1],)):1}, sc(-1,w))
def nm(m): return [EV[i] for i in m[0]]+[OD[i] for i in m[1]]
def bad(m):
    n=nm(m); return 'g' not in n and any(issrc(x) for x in n) and not any(isnd(x) for x in n)
def viol(p): return {m:c for m,c in subst(p,TRUE).items() if bad(m)}
# ---- linear algebra mod P0, exact kernels via rational a2 routines optional
def md(v):
    v=Fraction(v); return v.numerator*pow(v.denominator,-1,P0)%P0
def rk(images):
    """rank mod P0 after random projection"""
    images=[p for p in images if p]
    if not images: return 0
    nb=len(images)+60; M=nmod_mat(len(images),nb,P0); H_={}; rnd=random.Random(7)
    for i,p in enumerate(images):
        r=defaultdict(int)
        for k,v in p.items():
            if k not in H_: H_[k]=[(rnd.randrange(nb),rnd.randrange(1,P0)) for _ in range(4)]
            for u,c in H_[k]: r[u]+=md(v)*c
        for u,v in r.items(): M[i,u]=v%P0
    return M.rank()
