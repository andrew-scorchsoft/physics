"""Literal disk correlators of Grassmann-valued operator strings, with the b insertions included as
exp(sum_a dt^a B_a): inside every vertex operator c -> c + dx, dc -> dc + dlog(a), and X(p) -> X(p) - dp d(xi)(p).
Every dt^a is an odd generator anticommuting with all odd operators and odd field coefficients, so no separate
ordering rule for antighosts or moduli is needed.  Everything a correlator returns is
   {(sorted tuple of Grassmann/field generators): number},  generators extracted to the LEFT.
Elementary fields: c,b (derivative order), eta, xi' , and matter/phi composites E_k=(kind,position) of definite parity.
Conventions: b(z)c(w)~1/(z-w), xi(z)eta(w)~1/(z-w); <c c c>, <e^{-2phi}> positive in the order written below."""
import numpy as np, itertools, math
import mpmath as m
m.mp.dps=40
# ---------------- generators: name -> (rank, parity).  rank fixes the printed monomial order
GEN={}
def gen(name,rank,par): GEN[name]=(rank,par); return name
DT=['dt0','dt1','dt2','dt3']
for i,d in enumerate(DT): gen(d,1000+i,1)
# ---------------- matter/phi composites: parity, and exponent m_q of the neutral dressing (E-q)^m/(Y-q)^m
PAR=dict(J=1,O=0,Mu=1,Mu3=1,Yd=0,E=0,j=0)   # Yd here is e^{-2phi} only; its d(xi) is a separate odd field
MQ=dict(J=1,O=2,Mu=1,Mu3=3)
def det(M): return m.det(m.matrix(M)) if M else m.mpf(1)
def bc(seq):
    """seq: list of ('c',z,d) / ('b',z,d) in literal order"""
    s=1; cs=[]; bs=[]
    for f in seq:
        if f[0]=='c':
            if len(bs)&1: s=-s
            cs.append(f)
        else: bs.append(f)
    if len(cs)-len(bs)!=3: return 0
    rows=[[1 if d==0 else 0 for _,z,d in cs],[z if d==0 else 1 if d==1 else 0 for _,z,d in cs],[z*z if d==0 else 2*z if d==1 else 2 for _,z,d in cs]]
    for _,w,e in bs:
        r=[]
        for _,z,d in cs:
            # d_z^d d_w^e 1/(w-z)
            n=d+e; r.append(m.mpf(-1)**e*math.factorial(n)/(w-z)**(n+1))
        rows.append(r)
    k=len(bs); return s*(-1)**(k*(k+1)//2)*det(rows)
def xe(seq):
    """xi' and eta, small Hilbert space"""
    s=1; xs=[]; es=[]
    for f in seq:
        if f[0]=='dxi':
            if len(es)&1: s=-s
            xs.append(f)
        else: es.append(f)
    if len(xs)!=len(es): return 0
    k=len(xs)
    # <xi'(x) eta(y)> = -1/(x-y)^2 ; derivative d on eta
    M=[[ -m.mpf(1)*math.factorial(1+e)/(x-y)**(2+e) for _,y,e in es] for _,x,_ in xs]
    return s*(-1)**(k*(k-1)//2)*det(M)
class Matter:
    """F = base(non-neutral fields) * neutral dressing by e^{2phi}(E) and e^{-2phi}(Yd), normalised so E(p)Yd(y)->+(p-y)^4.
    pairs: list of index pairs of O fields contracted to the identity by the twist fields."""
    def __init__(s,base,pairs=()): s.base=base; s.pairs=pairs
    def __call__(s,seq):
        # parity sign: bring odd fields into the reference order of base
        odd=[f for f in seq if PAR[f[0]]]; names=[f[3] for f in odd]; ref=[n for n in s.base['odd']]
        if sorted(names)!=sorted(ref): return 0,None
        idx=[ref.index(n) for n in names]; sg=1
        for i in range(len(idx)):
            for k in range(i+1,len(idx)):
                if idx[i]>idx[k]: sg=-sg
        pos={f[3]:f[1] for f in seq}; E=[f for f in seq if f[0]=='E']; Y=[f for f in seq if f[0]=='Yd']
        q=[f for f in seq if f[0] in MQ]
        bal=2*len(E)-2*len(Y)-sum({'J':.5,'O':1,'Mu':.5,'Mu3':1.5}[f[0]] for f in q)
        if abs(bal+2)>1e-9: return 0,None
        val=s.base['f'](pos)*sg
        for a,b in itertools.combinations(E,2): val/=(a[1]-b[1])**4
        for a,b in itertools.combinations(Y,2): val/=(a[1]-b[1])**4
        for a in E:
            for b in Y: val*=(a[1]-b[1])**4
            for f in q: val*=(a[1]-f[1])**MQ[f[0]]
        for b in Y:
            for f in q: val/=(b[1]-f[1])**MQ[f[0]]
        def dlogE(a):
            r=0
            for o in E:
                if o is not a: r-=4/(a[1]-o[1])
            for b in Y: r+=4/(a[1]-b[1])
            for f in q: r+=MQ[f[0]]/(a[1]-f[1])
            return r
        for a in E:
            if a[2]==1: val*=dlogE(a)
        if sum(a[2] for a in E)>1:   # two differentiated exponentials: add the mixed term
            es=[a for a in E if a[2]==1]; assert len(es)==2
            val+=val/(dlogE(es[0])*dlogE(es[1]))*(-4/(es[0][1]-es[1][1])**2)
        return val,1
def isodd(f): return f[0] in('c','b','eta','dxi') or (f[0] in PAR and PAR[f[0]]==1)
def correlator(ops,matter):
    """ops: list of operators; operator = list of (number, [items]); item = ('g',name) or elementary field"""
    out={}
    for combo in itertools.product(*ops):
        num=m.mpf(1)
        for c,_ in combo: num=num*c
        if num==0: continue
        seq=[it for _,its in combo for it in its]
        # extract generators to the left
        gs=[];fs=[];s=1
        for it in seq:
            if it[0]=='g':
                if GEN[it[1]][1] and sum(isodd(f) for f in fs)&1: s=-s
                gs.append(it[1])
            else: fs.append(it)
        oddg=[g for g in gs if GEN[g][1]]
        if len(set(oddg))<len(oddg): continue
        for i in range(len(oddg)):
            for k in range(i+1,len(oddg)):
                if GEN[oddg[i]][0]>GEN[oddg[k]][0]: s=-s
        # split sectors
        sec=lambda f: 0 if f[0] in 'cb' else 1 if f[0] in('eta','dxi') else 2
        od=[sec(f) for f in fs if isodd(f)]
        for i in range(len(od)):
            for k in range(i+1,len(od)):
                if od[i]>od[k]: s=-s
        g=[f for f in fs if sec(f)==0]; x=[f for f in fs if sec(f)==1]; e=[f for f in fs if sec(f)==2]
        if sum(f[0]=='c' for f in g)-sum(f[0]=='b' for f in g)!=3 or sum(f[0]=='dxi' for f in x)*2!=len(x): continue
        F,ok=matter(e)
        if ok is None: continue
        v=num*s*bc(g)*xe(x)*F
        key=tuple(sorted(gs,key=lambda n:GEN[n][0])); out[key]=out.get(key,0)+v
    return {k:v for k,v in out.items() if abs(v)>1e-30}
# ---------------- vertex operators.  v: list of velocities dx^a ; L: list of dlog(local coordinate scale)^a
def c_(x,v): return [(1,[('c',x,0)])]+[(vv,[('g',DT[a])]) for a,vv in enumerate(v) if vv!=0]
def dc_(x,L): return [(1,[('c',x,1)])]+[(vv,[('g',DT[a])]) for a,vv in enumerate(L) if vv!=0]
def times(*fs):
    r=[]
    for combo in itertools.product(*fs):
        n=m.mpf(1); its=[]
        for c,i in combo: n=n*c; its=its+i
        r.append((n,its))
    return r
def fld(*f): return [(1,[f])]
def g_(name,c=1): return [(c,[('g',name)])]
def VW(x,v,tag): return times(c_(x,v),fld('O',x,0,tag))                       # c e^{-phi}Delta S : odd
def VWs(x,v,tag,L=()): return times(c_(x,v),dc_(x,L),fld('O',x,0,tag))         # c dc O : even
def VMu(x,v,tag): return times(c_(x,v),fld('Mu',x,0,tag))                      # even
def VMus(x,v,tag,L=()): return times(c_(x,v),dc_(x,L),fld('Mu3',x,0,tag))      # picture -3/2 dual : odd
def VY(x,v,tag): return times(c_(x,v),fld('dxi',x,0),fld('Yd',x,0,tag))        # even
def VD(x,v,L=()): return times(c_(x,v),dc_(x,L),fld('eta',x,0))                # odd
def Lam(z,zb,v,vb): return times(c_(z,v),fld('J',z,0,'J'),c_(zb,vb),fld('dxi',zb,0),fld('Yd',zb,0,'Yb'))
def PCO(p,v,k):
    e=lambda d:('E',p,d,'E%d'%k); q=-m.mpf(1)/4
    return [(2*q,[e(0),('eta',p,1),('b',p,0)]),(q,[e(1),('eta',p,0),('b',p,0)]),(q,[e(0),('eta',p,0),('b',p,1)]),
            (1,[('c',p,0),('dxi',p,0)])]+[(-vv,[('g',DT[a]),('dxi',p,0)]) for a,vv in enumerate(v) if vv!=0]
# ---------------- orientation of M(n boundary, m bulk):  d^2z.. dx_1..dx_n / (K_-1 K_0 K_1)
def orient(bulk,bdry,vecs):
    """bulk: list of z ; bdry: list of x ; vecs: list of (bulk velocities, boundary velocities). Moduli slots first, sl2 last."""
    rows=[]
    for vb,vx in vecs:
        r=[]
        for w in vb: r+=[m.re(w),m.im(w)]
        rows.append(r+[m.re(w) for w in vx])
    for n in range(3):
        r=[]
        for z in bulk: r+=[m.re(z**n),m.im(z**n)]
        rows.append(r+[m.mpf(x)**n for x in bdry])
    assert len(rows)==len(rows[0]),(len(rows),len(rows[0]))
    return m.det(m.matrix(rows))
sgn=lambda x: 1 if x>0 else -1
