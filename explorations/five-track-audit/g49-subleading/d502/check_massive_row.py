"""The gamma c c* (mu wbar, mubar w) row fed by the massive mixed-ghost/Ramond source, in every solution of the extended QME."""
from response import *
Bv,cv=space(12,0)
g_=('g',); gi=[bi[n] for n in B if n[0]=='g']
trunc=lambda x:{k:v for k,v in x.items() if not any(k[0][i] for i in gi)}
def key(d): return frozenset((k if isinstance(k,tuple) else (k,),v) for k,v in d.items())
where={}
for j,c in enumerate(cv): where.setdefault(frozenset(c),[]).append(j)
def coeffs(x):
    """coordinates of x in the invariant basis"""
    r={}
    bym={}
    for j,b in enumerate(Bv): pass
    return r
# functionals: coefficient vectors on closed cochains
dv=[delta(x) for x in Bv]; idx={}
for v in dv:
    for k in v: idx.setdefault(k,len(idx))
M=flint.nmod_mat(len(idx),len(Bv),P)
for j,v in enumerate(dv):
    for k,c in v.items(): M[idx[k],j]=c
N,r=M.nullspace(); assert r==77
def sol(c):
    x={}
    for j in range(len(Bv)):
        v=int(N[j,c])
        if v: x=add_(x,Bv[j],v)
    return x
sols=[sol(c) for c in range(r)]
def mono(*ns):
    x=one
    for n in ns: x=mul(x,V(*n))
    (k,c),=x.items(); return k,c
def func(ns):
    k,c=mono(*ns); ic=inv(c)
    return lambda x: x.get(k,0)*ic%P
# invariant built from u = eps^{ab} w_a wbar_b
u={}
for a in range(2):
    for b in range(2):
        if eps2[a][b]: u=add_(u,prod(V('w',a),V('wb',b)),eps2[a][b])
Kf=mul(mul(V('*','c'),V('c')),u); dKf=delta(Kf); assert not delta(dKf)
# read-off monomials: u = w0 wb1 - w1 wb0
beta=func([('*','c'),('c',),('g',0,0),('mu',0),('wb',1)])      # massive-source row, mu wbar
betab=func([('*','c'),('c',),('g',1,0),('mub',0),('w',0)])     # mubar w
fw=func([('*','w',0),('c',),('w',0),('w',0),('wb',1)])         # gauge slope on w
h=func([('*','la',0,0),('*','w',1),('c',),('w',1),('g',1,0)])
nrm=lambda f:f(dKf)
for nme,f in (("beta",beta),("betab",betab),("fw",fw)): print(nme,"on delta(c* c u):",rat(f(dKf)))
R=flint.nmod_mat(len(sols),2,P)
for i,x in enumerate(sols): R[i,0]=beta(x); R[i,1]=betab(x)
print("rank of the (mu wbar, mubar w) row pair over the 77 solutions:",R.rank())
assert R.rank()>=1
# every solution is delta-exact (H^0=0), so the rows are parameters of canonical maps. List the basis generators moving them.
Kv,_=space(12,-1); movers=[k for k in Kv if beta(delta(k)) or betab(delta(k))]
def content(x):
    k=next(iter(x)); out=[]
    for i,e in enumerate(k[0]):
        if e: out.append(str(B[i])+("^%d"%e if e>1 else ""))
    for i in range(len(F)):
        if (k[1]>>i)&1: out.append(str(F[i]))
    return " ".join(out)
print(len(movers),"of",len(Kv),"basis generators move the row; sample monomials:")
for k in movers: print("   ",content(k))
assert movers
# the slope itself is undone by the measure: body term, orbit-volume factor, sum
body=expO(trunc(dKf)); body={(a,b-1,c,x):(-v)%P for (a,b,c,x),v in body.items()}
for o in (0,2,4):
    b=finish(body,o,0); a=finish(expO(fcoef(trunc(dKf))),o,0); z=inv(Z0(o))
    print(f"F^{o}: measure/body {rat(b*z%P)}, gauge volume {rat(a*z%P)}, sum {rat((a+b)*z%P)}"); assert (a+b)%P==0 and a
# the other generator that moves the same row: K = gamma.la* c c*
Kl=next(k for k in movers if "'la'" in content(k))
dKl=delta(Kl); assert not delta(dKl) and beta(dKl)
left=trunc(dKl); body=[k for k in left if not any(str(n).startswith("('*'") and ((k[1]>>i)&1) for i,n in enumerate(F)) and not any(k[0][i] for i,n in enumerate(B) if n[0]=='*')]
print("generator gamma.la* c c*: terms surviving at gamma=0:",len(left),"antifield-free:",len(body)); assert not body
for o in (0,2,4): assert finish(expO(fcoef(left)),o,0)%P==0
print("its response is zero at F^0, F^2, F^4")
