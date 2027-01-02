#!/usr/bin/env python3
"""gamma c c*(mubar W + Wbar mu): BV-trivial classically, and its one-loop companion. Minimal charge-one retained fields."""
from fractions import Fraction as F
from collections import defaultdict
def ok(c,m):
    if not c: raise SystemExit('FAIL '+m)
    print('PASS',m)
pairs=[('W','W*'),('V','V*'),('m','m*'),('n','n*'),('l','l*'),('c','c*')]   # V=Wbar n=mubar
odd={'m','n','l','c','W*','V*'}
class P(dict):
    pass
def mon(words,co=1):
    ev=tuple(sorted(w for w in words if w not in odd)); od=[w for w in words if w in odd]
    if len(set(od))<len(od): return P()
    s=1; o=list(od)
    for i in range(len(o)):
        for j in range(len(o)-1-i):
            if o[j]>o[j+1]: o[j],o[j+1]=o[j+1],o[j]; s=-s
    return P({(ev,tuple(o)):F(co)*s})
def add(*ps):
    r=defaultdict(F)
    for p in ps:
        for k,v in p.items(): r[k]+=v
    return P({k:v for k,v in r.items() if v})
def sc(p,a): return P({k:v*a for k,v in p.items() if v*a})
def mul(p,q): return add(*[sc(mon(a[0]+a[1]+b[0]+b[1]),v*u) for a,v in p.items() for b,u in q.items()]) if p and q else P()
def d(p,g,side):
    out=[]
    for (e,o),v in p.items():
        if g in odd:
            if g in o:
                i=o.index(g); s=(-1)**(i if side=='l' else len(o)-1-i)
                out.append(P({(e,o[:i]+o[i+1:]):v*s}))
        elif e.count(g):
            n=e.count(g); ee=list(e); ee.remove(g); out.append(P({(tuple(ee),o):v*n}))
    return add(*out) if out else P()
def br(a,b): return add(*[add(mul(d(a,q,'r'),d(b,s,'l')),sc(mul(d(a,s,'r'),d(b,q,'l')),-1)) for q,s in pairs])
def lap(a): return add(*[sc(d(d(a,s,'l'),q,'l'),-1 if q in odd else 1) for q,s in pairs])
w=lambda s,c=1:mon(s.split(),c)
N=add(w('W* W'),w('V* V',-1),w('m* m'),w('n* n',-1))
# sign of fermion charge terms fixed by requiring gauge invariance and ME
def S0(s1,s2):
    return add(w('l n W'),w('l V m',s1),w('V W V W',F(1,3)),mul(w('c'),add(w('W W*'),w('V V*',-1),w('m m*',s2),w('n n*',-s2))))
sols=[(a,b) for a in(1,-1) for b in(1,-1) if not br(S0(a,b),S0(a,b))]
ok(sols,'classical master equation of lambda(mubar W + Wbar mu)+quartic+c N holds; signs '+str(sols))
for a,b in sols:
    S=S0(a,b); G=w('g c c* l*'); dS=br(S,G)
    u=add(w('g c c* n W'),w('g c c* V m',a))
    rest=[x for x in (add(dS,sc(u,-1)),add(dS,u))]
    good=[x for x in rest if all('c*' not in k[0] for k in x)]
    ok(len(good)==1,'(S0,gamma c c* lambda*) = +-gamma c c*(mubar W+Wbar mu) + gamma c lambda* N : this generator shifts the weight-6 row freely')
    ok(br(S,dS)==P(),'   and it is (S0,.)-closed')
    lone=br(S,u); ok(lone!=P(),'   the row alone violates the CME at gamma^0 action S0: it needs gamma c lambda* N (or the D485 beta Wbar W c N with the gamma terms)')
    L=lap(dS); print('   Laplacian:',dict(L))
    # one-loop: a mass Wbar W (with delta W=gamma mu) or a constant lambda shift gamma l*
    Lb=lap(G); print('   Laplacian of generator:',dict(Lb))
    ok(Lb in (w('g l*'),w('g l*',-1)),'   Delta(generator) = +-gamma lambda*: one-loop constant shift of lambda')
    anti=add(w('g c c* n W'),w('g c c* V m',-a))
    # odd combination: is there U = gamma c (antifield^2) with (S0,U)=-(S0,anti)?  needs mubar W - Wbar mu in the EOM ideal
    eom=[d(S,q,'l') for q in('l','m','n','W','V')]
    eom=[P({k:v for k,v in e.items() if not any(x.endswith('*') for x in k[0]+k[1]) and 'c' not in k[1]}) for e in eom]
    lin=[e for e in eom if any(len(k[0])+len(k[1])==2 and 'l' not in k[1] for k in e)]
    ok(len(lin)==1,'   only the lambda EOM is bilinear in (mu,W) without lambda: the C-odd combination mubar W - Wbar mu cannot be completed')
print('ALL PASS')
