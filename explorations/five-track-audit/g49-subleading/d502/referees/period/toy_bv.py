"""Toy with a polynomial K that connects two theories with the SAME exact compact rigid U(1) on every mode,
spectator included, but different integrals. Own small BV engine; no code shared with the repository.
Fields: w, z charge +1 (z = spectator), x1..x6 neutral, X=sum x_i^2, ghost c. S = X(N+R) + X^2/4, N=|w|^2, R=|z|^2."""
from fractions import Fraction as Fr
from collections import defaultdict
import numpy as np
from scipy.integrate import quad
EV=['w','wb','z','zb']+[f'x{i}' for i in range(6)]+['cs','g']; OD=['c']+[n+'*' for n in EV[:10]]
E={n:i for i,n in enumerate(EV)}; O={n:i for i,n in enumerate(OD)}
PAIR=[(n,n+'*') for n in EV[:10]]+[('c','cs')]
def cl(p): return {k:v for k,v in p.items() if v}
def add(*ps):
    r=defaultdict(int)
    for p in ps:
        for k,v in p.items(): r[k]+=v
    return cl(r)
def sc(a,p): return cl({k:a*v for k,v in p.items()})
def V(n): 
    e=[0]*len(EV)
    if n in E: e[E[n]]=1; return {(tuple(e),()):1}
    return {(tuple(e),(O[n],)):1}
def mul(p,*qs):
    for q in qs:
        r=defaultdict(int)
        for (e1,o1),a in p.items():
            for (e2,o2),b in q.items():
                if set(o1)&set(o2): continue
                s=sum(x>y for x in o1 for y in o2)
                r[tuple(map(sum,zip(e1,e2))),tuple(sorted(o1+o2))]+=a*b*(-1)**s
        p=cl(r)
    return p
def d(p,n,side):
    r=defaultdict(int)
    for (e,o),a in p.items():
        if n in E:
            i=E[n]
            if e[i]: f=list(e); f[i]-=1; r[tuple(f),o]+=a*e[i]
        elif O[n] in o:
            j=o.index(O[n]); k=j if side=='l' else len(o)-1-j
            r[e,o[:j]+o[j+1:]]+=a*(-1)**k
    return cl(r)
def br(A,B):
    return add(*[t for f,s in PAIR for t in (mul(d(A,f,'r'),d(B,s,'l')),sc(-1,mul(d(A,s,'r'),d(B,f,'l'))))])
def Del(A): return add(*[sc(-1 if f=='c' else 1,d(d(A,s,'l'),f,'l')) for f,s in PAIR])
one={(tuple([0]*len(EV)),()):1}; g=V('g'); c=V('c')
X=add(*[mul(V(f'x{i}'),V(f'x{i}')) for i in range(6)]); N=mul(V('w'),V('wb')); R=mul(V('z'),V('zb'))
S=add(mul(X,add(N,R)),sc(Fr(1,4),mul(X,X)))
T=add(*[mul(c,add(mul(V(q),V(q+'*')),sc(-1,mul(V(q+'b'),V(q+'b*'))))) for q in 'wz'])
S4=add(S,T); assert br(S4,S4)=={} and Del(S4)=={}
def delta(K,s): return add(br(S4,K),sc(s,mul(g,Del(K))))
def dd(P,s): return add(br(S4,P),sc(s,mul(g,Del(P))))
Ks={'kappa':mul(X,c,V('cs')),'K_w':mul(c,V('w*'),V('wb*')),'K_z':mul(c,V('z*'),V('zb*'))}
# sign: int e^{-S/g} is invariant under w->w-eps*u, so a field redefinition K=u w* must give +-(u.S - g div u); take u=w
u=mul(V('w'),V('w*')); Nw=mul(V('w'),d(S,'w','l'))
ok=[s for s in (1,-1) if delta(u,s) in (add(Nw,sc(-1,g)),sc(-1,add(Nw,sc(-1,g))))]; assert len(ok)==1; s=ok[0]
assert all(dd(delta(K,s),s)=={} for K in [u,*Ks.values()]); print('sign of g Delta fixed by the u-type generator:',s)
im={k:delta(K,s) for k,K in Ks.items()}
nm=lambda p:{' '.join([f'{n}^{x}' for n,x in zip(EV,e) if x]+[OD[i] for i in o]):str(v) for (e,o),v in p.items()}
for k in ('kappa','K_w','K_z'): print(k,'->',{a:b for a,b in nm(im[k]).items() if 'x0' in a})
hit=[(a,b) for a in (1,-1) for b in (1,-1) if all('c'not in k for k in [OD[i] for p in [add(im['kappa'],sc(a,im['K_w']),sc(b,im['K_z']))] for (e,o) in p for i in o])]
assert len(hit)==1; a,b=hit[0]; tot=add(im['kappa'],sc(a,im['K_w']),sc(b,im['K_z']))
print('kappa + (%d)K_w + (%d)K_z changes S4 by:'%(a,b),{k:v for k,v in nm(tot).items()})
assert tot in (mul(g,X),sc(-1,mul(g,X))); print('PROVED (exact): dK = +-g X, no change at all to the U(1) law of w, z or anything else')
sg=1 if tot==mul(g,X) else -1
# integrals (g=1). probe z: density x^5 * int d^2w e^{-XN} = x^5/X ; z integrated too: x^5/X^2
for lab,p in (('z a probe',3),('z integrated',1)):
    Z=lambda e:quad(lambda x:x**p*np.exp(-x**4/4-e*x*x),0,8)[0]
    e=1e-4; num=(Z(e)-Z(-e))/(2*e)/Z(0); av=quad(lambda x:x**(p+2)*np.exp(-x**4/4),0,8)[0]/Z(0)
    print(f'{lab}: d ln(int e^-S /2pi)/d eps for action S+eps g X = {num:.6f};  <kappa> = {av:.6f};  sum = {num+av:.1e}')
