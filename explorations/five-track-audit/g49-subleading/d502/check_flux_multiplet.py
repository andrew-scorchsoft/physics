"""At nonzero momentum the photon source is not inert: supersymmetry rotates it into the D3 gaugino, then the D3 scalar and gauge ghost.
Add the whole constant D3 multiplet as sources, s c3 = gamma gamma phi, s phi = gamma psi, s psi = F gamma, s F = 0, and redo weight six.
Light fields are measured relative to the D3; true fields are X+phi, la+psi, D+F, c+c3.

Result: without further input, consistent deformations exist and one moves the F^4 coefficient (the loophole).
Disk rule: at order 1/g the worldsheet has one boundary circle, so D3 sources can appear only with D(-1)-D3 strings. That removes every class."""
import os, sys; os.environ["D3MULT"]="2"
from cohomology import *
import cohomology as co, numpy as np
ren={'X':'ph','la':'ps','D':'F'}
for n in B+F:
    if n[0] in('ph','ps','c3'):
        src=({'ph':'X','ps':'la','c3':'c'}[n[0]],)+n[1:]; x={}
        for k,c in Qimg[src].items():
            y=one
            for i,m in enumerate(B):
                for _ in range(k[0][i]): y=mul(y,var((ren.get(m[0],m[0]),)+m[1:]))
            for i,m in enumerate(F):
                if k[1]>>i&1: y=mul(y,var((ren.get(m[0],m[0]),)+m[1:]))
            x=add_(x,y,c)
        Qimg[n]=x
for n in B+F:
    if n[0] in('ph','ps','F'): assert not delta(delta(var(n)))
def crank(vs,seed=7):
    """rank after hashing columns to len(vs)+30 random combinations; a lower bound, and exact with overwhelming probability"""
    n=len(vs); m=n+30; rng=np.random.default_rng(seed); idx={}
    for v in vs:
        for k in v: idx.setdefault(k,len(idx))
    H=rng.integers(0,m,size=(len(idx),3)); K=rng.integers(1,P,size=(len(idx),3)); M=flint.nmod_mat(n,m,P)
    for i,v in enumerate(vs):
        row=defaultdict(int)
        for k,c in v.items():
            j=idx[k]
            for h,q in zip(H[j],K[j]): row[int(h)]+=int(q)*c
        for h,c in row.items(): M[i,h]=c%P
    return M.rank()
A,ca=space(12,-1); C,cc=space(12,0); dA=[delta(x) for x in A]; dC=[delta(x) for x in C]; rA=crank(dA)
src={'X':'ph','la':'ps','D':'F','c':'c3'}; ND={'w','wb','mu','mub'}; SRC={'ph','ps','F','c3'}
sub_={}
for n in B+F:
    sub_[n]=add_(var(n),var((src[n[0]],)+n[1:]),-1) if n[0] in src else var(n)   # X = X_true - phi etc.
import functools
@functools.lru_cache(None)
def true_mono(m):
    x=one
    for i,n in enumerate(B):
        for _ in range(m[0][i]): x=mul(x,sub_[n])
    for i,n in enumerate(F):
        if m[1]>>i&1: x=mul(x,sub_[n])
    return x
def true(x):
    r=defaultdict(int)
    for m,c in x.items():
        for k,v in true_mono(m).items(): r[k]+=c*v
    return {k:v%P for k,v in r.items() if v%P}
base=lambda n:n[1] if n[0]=='*' else n[0]
ib=[i for i,n in enumerate(B) if base(n) in SRC]; fb=sum(1<<i for i,n in enumerate(F) if base(n) in SRC)
nb=[i for i,n in enumerate(B) if base(n) in ND]; nf=sum(1<<i for i,n in enumerate(F) if base(n) in ND)
gi=bi[('gs',)]
def forbidden(k): # disk order, D3 source present, no D(-1)-D3 string
    return k[0][gi]==0 and (k[1]&fb or any(k[0][i] for i in ib)) and not(k[1]&nf or any(k[0][i] for i in nb))
# the shift of a field by a varying source adds field* (s source) to the master action
St=true(S0)
for nm in('X','la','c'):
    opts=[]
    for sg in(1,-1):
        T=St
        for f in fields:
            if f[0]==nm: T=add_(T,mul(var(anti[f]),true(Qimg[f]) if 0 else Qimg[(src[nm],)+f[1:]]),sg)
        opts.append((sum(forbidden(k) for k in T),T))
    St=min(opts,key=lambda t:t[0])[1]
badS=[k for k in St if forbidden(k)]
assert not badS,badS[:5]
print("leading action obeys the disk rule")
bad=[{k:v for k,v in true(x).items() if forbidden(k)} for x in C]
off={}
def stack(cols):
    rows={}; 
    for c in cols:
        for k in c: rows.setdefault(k,len(rows))
    return rows
def cm(vs,m,seed):
    rng=np.random.default_rng(seed); idx={}
    for v in vs:
        for k in v: idx.setdefault(k,len(idx))
    M=flint.nmod_mat(m,len(vs),P)
    if not idx: return M
    H=rng.integers(0,m,size=(len(idx),3)); K=rng.integers(1,P,size=(len(idx),3))
    for i,v in enumerate(vs):
        col=defaultdict(int)
        for k,c in v.items():
            j=idx[k]
            for h,q in zip(H[j],K[j]): col[int(h)]+=int(q)*c
        for h,c in col.items(): M[h,i]=c%P
    return M
n=len(C); M1=cm(bad,n+30,1); M2=cm(dC,n+30,2)
print("disk-rule conditions",M1.rank(),"allowed cochains",n-M1.rank())
M=flint.nmod_mat(2*(n+30),n,P)
for i in range(n+30):
    for j in range(n): M[i,j]=M1[i,j]; M[i+n+30,j]=M2[i,j]
N,r=M.nullspace(); print("closed cochains obeying the disk rule",r)
vec=[]
for c in range(r):
    x={}
    for j in range(n):
        v=int(N[j,c])
        if v: x=add_(x,C[j],v)
    vec.append(x)
assert all(not any(forbidden(k) for k in true(x)) and not delta(x) for x in vec[:10])
new=crank(dA+vec)-rA; print("nontrivial classes obeying the disk rule:",new); assert new==0
import response as rs
def restrict(x):
    badi=[i for i,q in enumerate(B) if q[0] in('g','ph')]; bf=sum(1<<i for i,q in enumerate(F) if q[0] in('ps','c3'))
    return {k:v for k,v in x.items() if not k[1]&bf and not any(k[0][i] for i in badi)}
z0=[rs.Z0(o) for o in (0,2,4,6)]
def body(x):
    e=rs.expO(restrict(x)); e={(a,b-1,c,y):(-v)%P for (a,b,c,y),v in e.items()}
    return [rs.rat(rs.finish(e,o,0)*rs.inv(z)%P) for o,z in zip((0,2,4,6),z0)]
print("---- classes without the disk rule, and their F^0,2,4,6 body responses")
N2,r2=M2.nullspace(); 
w=[]
for c in range(r2):
    x={}
    for j in range(n):
        v=int(N2[j,c])
        if v: x=add_(x,C[j],v)
    w.append(x)
h=crank(dA+w)-rA; print("closed",r2,"nontrivial classes",h); assert h==2
# A representative with a strict-in-F response: exact cochains with D3-source letters have none beyond the gauge-volume pair
ker=[body(x) for x in w if crank(dA+[x])>rA]
print("responses of nontrivial basis vectors:",ker[:6])
# control: within source degree >= 1 no body response comes from exact terms, so the response below belongs to the class
deg=lambda c: sum(k for s,k in c if s[0] in SRC)
J=[j for j in range(n) if deg(cc[j])>=1 and not any(s[0]=='c3' for s,k in cc[j])]
Md=cm([dC[j] for j in J],len(J)+30,21); Nd,rd=Md.nullspace(); Kd=[]
for c in range(rd):
    x={}
    for i,j in enumerate(J):
        v=int(Nd[i,c])
        if v: x=add_(x,C[j],v)
    Kd.append(x)
hit=[x for x in Kd if crank(dA+[x])>rA]; print("closed with D3 sources",rd,"nontrivial",len(hit),"responses F^0,2,4,6:",[body(x) for x in hit])
assert any(body(x)[2]!="0/1" for x in hit)
print("---- rank-one cone gamma_aA = s_a t_A")
gix={bi[('g',a,A_)]:(a,A_) for a in range(2) for A_ in range(4)}
def sg(x):
    r=defaultdict(int)
    for (b,f),c in x.items():
        st=[0]*6; bb=list(b)
        for i,(a,A_) in gix.items():
            st[a]+=b[i]; st[2+A_]+=b[i]; bb[i]=0
        r[(tuple(bb)+tuple(st),f)]+=c
    return {k:v%P for k,v in r.items() if v%P}
sC=[sg(x) for x in C]; sdC=[sg(x) for x in dC]; sdA=[sg(x) for x in dA]; sbad=[sg(x) for x in bad]
rC0=crank(sC); rk=crank(sdC); ra=crank(sdA); print("cone cochains",rC0,"closed",rC0-rk,"exact",ra,"H^0",rC0-rk-ra)
def joint(vs):
    Ms=[cm(v,n+30,11+i) for i,v in enumerate(vs)]; M=flint.nmod_mat(len(Ms)*(n+30),n,P)
    for q,X in enumerate(Ms):
        for i in range(n+30):
            for j in range(n): M[q*(n+30)+i,j]=X[i,j]
    N,r=M.nullspace(); out=[]
    for c in range(r):
        x={}
        for j in range(n):
            v=int(N[j,c])
            if v: x=add_(x,C[j],v)
        out.append(x)
    return out
v2=joint([sbad,sdC]); print("closed on the cone and obeying the disk rule (with kernel)",len(v2)); nc=crank(sdA+[sg(x) for x in v2])-ra
print("nontrivial cone classes obeying the disk rule:",nc); assert nc==0
