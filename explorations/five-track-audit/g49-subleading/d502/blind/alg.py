"""Supercommutative polynomials: dict {(even,odd):coef}; even=sorted tuple of var ids (repeats), odd=sorted tuple."""
import itertools
from fractions import Fraction
from collections import defaultdict
EV=[];OD=[]   # names
VID={}
INFO={}       # name -> (kind, weight2, gh, charge, su2wt, su4wt(4), field group)
def e4(A,s=1):
    v=[0]*4; v[A]=s; return tuple(v)
def add4(*v): return tuple(sum(x) for x in zip(*v))
Z4=(0,0,0,0)
GROUPS={}
def reg(name,odd,w2,gh,q,h,v4,grp):
    (OD if odd else EV).append(name)
    vid=('o',len(OD)-1) if odd else ('e',len(EV)-1)
    VID[name]=vid; INFO[vid]=(w2,gh,q,h,v4,grp,name); GROUPS.setdefault(grp,[]).append(vid)
H=[1,-1]
PAIRS=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
for a in (0,1): reg(f'w{a}',0,2,0,1,H[a],Z4,'w')
for a in (0,1): reg(f'b{a}',0,2,0,-1,H[a],Z4,'b')
for A,B in PAIRS: reg(f'x{A}{B}',0,2,0,0,0,add4(e4(A,-1),e4(B,-1)),'x')
for A in range(4): reg(f'ms{A}',0,5,-1,-1,0,e4(A,-1),'ms')
for A in range(4): reg(f'ns{A}',0,5,-1,1,0,e4(A,-1),'ns')
for a in (0,1):
  for A in range(4): reg(f'ls{a}{A}',0,5,-1,0,-H[a],e4(A,1),'ls')
reg('cs',0,8,-2,0,0,Z4,'cs')
for a in (0,1):
  for A in range(4): reg(f'y{a}{A}',0,-1,1,0,H[a],e4(A,-1),'y')
for n,h in (('F00',2),('F01',0),('F11',-2)): reg(n,0,4,0,0,h,Z4,'F')
reg('g',0,8,0,0,0,Z4,'g')
for A in range(4): reg(f'm{A}',1,3,0,1,0,e4(A),'m')
for A in range(4): reg(f'n{A}',1,3,0,-1,0,e4(A),'n')
for a in (0,1):
  for A in range(4): reg(f'l{a}{A}',1,3,0,0,H[a],e4(A,-1),'l')
reg('c',1,0,1,0,0,Z4,'c')
for a in (0,1): reg(f'ws{a}',1,6,-1,-1,-H[a],Z4,'ws')
for a in (0,1): reg(f'bs{a}',1,6,-1,1,-H[a],Z4,'bs')
for A,B in PAIRS: reg(f'xs{A}{B}',1,6,-1,0,0,add4(e4(A),e4(B)),'xs')
# conjugate pairs field->antifield
CONJ=[(f'w{a}',f'ws{a}') for a in (0,1)]+[(f'b{a}',f'bs{a}') for a in (0,1)]+[(f'x{A}{B}',f'xs{A}{B}') for A,B in PAIRS]\
 +[(f'm{A}',f'ms{A}') for A in range(4)]+[(f'n{A}',f'ns{A}') for A in range(4)]+[(f'l{a}{A}',f'ls{a}{A}') for a in (0,1) for A in range(4)]+[('c','cs')]
def V(name):
    k,i=VID[name]; return {((i,),()):1} if k=='e' else {((),(i,)):1}
def clean(p): return {k:v for k,v in p.items() if v!=0}
def add(*ps):
    r=defaultdict(int)
    for p in ps:
        for k,v in p.items(): r[k]+=v
    return clean(r)
def sc(c,p): return {k:c*v for k,v in p.items()} if c else {}
def omul(a,b):
    if not a: return 1,b
    if not b: return 1,a
    if set(a)&set(b): return 0,None
    s=sum(1 for x in a for y in b if x>y)
    return (-1 if s&1 else 1),tuple(sorted(a+b))
def mul(p,q):
    r=defaultdict(int)
    for (e1,o1),c1 in p.items():
        for (e2,o2),c2 in q.items():
            s,o=omul(o1,o2)
            if s: r[(tuple(sorted(e1+e2)),o)]+=s*c1*c2
    return clean(r)
def prod(*ps):
    r={((),()):1}
    for p in ps: r=mul(r,p)
    return r
def dL(p,vid):
    k,i=vid; r=defaultdict(int)
    if k=='e':
        for (e,o),c in p.items():
            n=e.count(i)
            if n:
                j=e.index(i); r[(e[:j]+e[j+1:],o)]+=c*n
    else:
        for (e,o),c in p.items():
            if i in o:
                j=o.index(i); r[(e,o[:j]+o[j+1:])]+=c*(-1 if j&1 else 1)
    return clean(r)
CP=[(VID[a],VID[b]) for a,b in CONJ]
def Delta(p):
    out=[]
    for f,a in CP:
        out.append(sc(-1 if f[0]=='o' else 1, dL(dL(p,a),f)))
    return add(*out)
def brS(S,O):
    """(S,O) for even S from second-order property of Delta"""
    return add(Delta(mul(S,O)),sc(-1,mul(Delta(S),O)),sc(-1,mul(S,Delta(O))))
def name(mon):
    e,o=mon
    return '*'.join([EV[i] for i in e]+[OD[i] for i in o]) or '1'
def chi(A,B):
    if A==B: return {}
    return V(f'x{A}{B}') if A<B else sc(-1,V(f'x{B}{A}'))
def perm_sign(p):
    s=1
    for i in range(len(p)):
        for j in range(i+1,len(p)):
            if p[i]>p[j]: s=-s
            elif p[i]==p[j]: return 0
    return s
def chit(A,B):
    """chi~^{AB}=1/2 eps^{ABCD}chi_CD"""
    out=[]
    for C,D in PAIRS:
        s=perm_sign((A,B,C,D))
        if s: out.append(sc(s,chi(C,D)))
    return add(*out)
EPS=[(0,1,1),(1,0,-1)]
