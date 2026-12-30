"""Redo the Conway-class steps exactly from ref_classes.g output. usage: ref_exact.py co0.txt"""
import sys
from math import gcd
from fractions import Fraction as F
rows=[]
for l in open(sys.argv[1]):
    if l.startswith('C '):
        o,ev=l[2:].split(' ',1);o=int(o);ev=[int(x) for x in ev.strip(' []\n').split(',')];rows.append((o,ev[-1:]+ev[:-1]))   # ev[a]=mult of e(a/o)
def kof(S,N): return next(k for k in range(1,N+1) if all(x in S for x in range(0,N,k) ) and all((k*t)%N in S for t in range(N)))
def frame(N,ev):
    m={};
    for a in sorted([a for a in range(1,N+1) if N%a==0],reverse=True): m[a]=ev[(N//a)%N]-sum(c for b,c in m.items() if b%a==0)
    # primitive a-th roots have multiplicity sum_{a|b} m_b
    return {a:c for a,c in sorted(m.items()) if c}
nm=lambda m:'.'.join(f'{a}^{c}' for a,c in m.items())
print('classes',len(rows),'distinct spectra',len({(o,tuple(e)) for o,e in rows}))
r4=[(o,e) for o,e in rows if e[0]>=3];sh={nm(frame(o,e)):(o,e) for o,e in r4}
print('fix>=3 dims: classes',len(r4),'spectra',len(sh),'min fixed',min(e[0] for o,e in r4),'orders',sorted({o for o,e in r4}))
from shapes import shapes,name
mine={name(m).replace('^',':') for m in shapes};th={'.'.join(f'{a}:{c}' if c!=1 else str(a) for a,c in frame(o,e).items()) for o,e in r4}
print('agrees with the 42-list used:',mine==th)
for s,(N,e) in sorted(sh.items(),key=lambda x:-x[1][0]):
    S={a for a in range(N) if e[a]}|{0};k=kof(S,N)
    if k>1 or N>=14: print('  16 susy',s,'N',N,'k_KK',k,'fail',F(N-len(S),N))
res=[]
for N,e in rows:
    for a in range(1,N):                       # right angle +-a/N twice (all choices, not only 1/M)
        need=2 if 2*a!=N else 4
        if e[a]>=need:
            L=list(e);
            if 2*a==N: L[a]-=4
            else: L[a]-=2;L[N-a]-=2
            S={(x+y)%N for x in range(N) if L[x]>0 or x==0 for y in (0,a,-a)};E=F(-1)+sum(F(1,2)*F(x,N)*(1-F(x,N))*L[x] for x in range(N))/2
            x=(-E*N)%1;res.append((kof(S,N),N,str(F(N-len(S),N)),N//gcd(a,N),nm(frame(N,e)),'E',str(E),'lam',x.denominator if x else 1))
res=sorted(set(res),key=lambda r:(-r[0],-r[1]));print('8 susy, Leech:',len(res));[print('  ',r) for r in res[:12]]
