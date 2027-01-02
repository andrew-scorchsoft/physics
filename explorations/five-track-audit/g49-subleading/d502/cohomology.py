from s0 import *
from enum_bv import contents, monos, spec
import numpy as np, flint, sys
S0=makeS0(1)
# ---- derivations given by images of generators (left derivation, parity pr)
def deriv_table(img):
    return img
def apply(img,pr,mono):
    """apply derivation with generator images img (dict name->poly) of parity pr to monomial; fermions in canonical order"""
    b,f=mono; r={}
    fers=[i for i in range(len(F)) if f>>i&1]
    for i in range(nB):
        if b[i] and B[i] in img:
            rest=(b[:i]+(b[i]-1,)+b[i+1:],0)
            x=mul({rest:b[i]%P},img[B[i]]); x=mul(x,{((0,)*nB,f):1}); r=add_(r,x)
    for j,i in enumerate(fers):
        if F[i] in img:
            lo=f&((1<<i)-1); hi=f>>(i+1)<<(i+1)
            x=mul({(b,lo):(-1 if (pr and j&1) else 1)},img[F[i]]); x=mul(x,{((0,)*nB,hi):1}); r=add_(r,x)
    return r
Qimg={}
for n in B+F:
    x=bracket(S0,var(n))
    if x: Qimg[n]=x
def delta(x,quantum=True):
    r=defaultdict(int)
    for m,c in x.items():
        for k,v in cache(m).items(): r[k]+=c*v
    return {k:v%P for k,v in r.items() if v%P}
_c={}
def cache(m):
    if m not in _c:
        y=apply(Qimg,1,m); _c[m]=add_(y,mul(V('gs'),Delta({m:1})),-1)
    return _c[m]
# ---- raising operators (and lowering not needed on zero weight)
def rais():
    ops=[]
    # SU(2): a=1 -> a=0 on lower doublets; on antifields (dual) : f*_0 -> - f*_1
    def lin(act): # act: name -> list of (name,coef) on non-antifield; extend to antifields dually
        img={}
        for n in B+F:
            if n[0]=='*': continue
            x={}
            for m,c in act(n): x=add_(x,var(m),c)
            if x: img[n]=x
        for f in fields:
            for m,c in act(f):
                # f -> c m ; dual: m* -> -c f*
                img[S(*m)]=add_(img.get(S(*m),{}),var(S(*f)),-c)
        return img
    def su2(n):
        k=n[0]
        if k in('w','wb','z','zb'): return [((k,0),1)] if n[1]==1 else []
        if k in('la','g','ps'): return [((k,0,n[2]),1)] if n[1]==1 else []
        if k in('D','F'):
            return {(0,0):[],(0,1):[((k,0,0),1)],(1,1):[((k,0,1),2)]}[n[1:]]
        return []
    ops.append(lin(su2))
    for i in range(3):
        def su4(n,i=i):
            k=n[0]
            if k in('mu','mub','nu','nub'): return [((k,i),1)] if n[1]==i+1 else []
            if k in('la','g','ps'): return [((k,n[1],i+1),-1)] if n[2]==i else []
            if k in('X','ph'):
                r=[]
                for pos in (1,2):
                    if n[pos]==i+1:
                        m=list(n[1:]); m[pos-1]=i
                        if m[0]!=m[1]:
                            s=1
                            if m[0]>m[1]: m=m[::-1]; s=-1
                            r.append(((k,)+tuple(m),s))
                return r
            return []
        ops.append(lin(su4))
    return ops
R=rais()
for o in R: # check invariance of S0
    tot={}
    for m,c in S0.items(): tot=add_(tot,apply(o,0,m),c)
    assert not tot,"S0 not invariant"
def nullspace(M,nc):
    """M list of dict rows? here dense flint matrix rows x cols ; return basis as list of vectors"""
    N,r=M.nullspace()
    return N,r
def invariants(content):
    ms=monos(content); n=len(ms)
    if n==0: return []
    rows={}; ent=[]
    for j,m in enumerate(ms):
        for oi,o in enumerate(R):
            for k,v in apply(o,0,m).items():
                i=rows.setdefault((oi,k),len(rows)); ent.append((i,j,v))
    if not rows: return [{m:1} for m in ms]
    # random row compression to keep small
    nr=min(len(rows),n+12)
    rng=np.random.default_rng(1)
    if len(rows)>nr:
        # each original row hashed into 3 random compressed rows with random coeffs
        A=np.zeros((nr,n),dtype=object)
        H=rng.integers(0,nr,size=(len(rows),4)); K=rng.integers(1,P,size=(len(rows),4))
        acc=defaultdict(int)
        for i,j,v in ent:
            for h,k in zip(H[i],K[i]): acc[(int(h),j)]+=int(k)*v
        M=flint.nmod_mat(nr,n,P)
        for (i,j),v in acc.items(): M[i,j]=v%P
    else:
        M=flint.nmod_mat(len(rows),n,P)
        for i,j,v in ent: M[i,j]=int(M[i,j])+v
    N,r=M.nullspace()
    out=[]
    for c in range(r):
        x={}
        for j in range(n):
            v=int(N[j,c])
            if v: x[ms[j]]=v
        out.append(x)
    # verify
    for x in out[:3]:
        for o in R:
            tot=defaultdict(int)
            for m,c in x.items():
                for k,v in apply(o,0,m).items(): tot[k]+=c*v
            assert all(v%P==0 for v in tot.values()),("compression loss",content)
    return out
def space(w2,gh):
    res=[];cont=[]
    for c in contents(w2,gh):
        for x in invariants(c): res.append(x);cont.append(c)
    return res,cont
def rank(vs):
    idx={}
    for v in vs:
        for k in v: idx.setdefault(k,len(idx))
    if not idx: return 0
    M=flint.nmod_mat(len(vs),len(idx),P)
    for i,v in enumerate(vs):
        for k,c in v.items(): M[i,idx[k]]=c
    return M.rank()
if __name__=="__main__":
    w2=int(sys.argv[1])
    A,ca=space(w2,-1);print("dim C^-1",len(A),flush=True)
    Bv,cb=space(w2,0);print("dim C^0",len(Bv),flush=True)
    dA=[delta(x) for x in A]; rA=rank(dA)
    dB=[delta(x) for x in Bv]; rB=rank(dB)
    for x in dA[:40]: assert not delta(x)
    print("rank d:-1->0",rA,"ker on C^0",len(Bv)-rB,"H^0 =",len(Bv)-rB-rA)
    Cm,_=space(w2,-2); rC=rank([delta(x) for x in Cm]) if Cm else 0
    print("dim C^-2",len(Cm),"H^-1 =",len(A)-rA-rC)
