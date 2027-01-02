"""Does the charge rate of a string ending on a second (spectator) D3 admit a half-order deformation? Independent engine.
Cochains are bilinear in the spectator strings, classical. That is enough at this weight: a one-loop bilinear of relative weight two
is g z zbar, which has no antifield and so cannot change a charge rate.
With an argument "flux" the full constant D3 multiplet is included, the spectator brane has no flux, and the disk rule is imposed.
"flux cone" does the same on the rank-one cone gamma_aA = s_a t_A, where the disk rule is needed: without it 2 classes survive."""
import os, sys; FLUX='flux' in sys.argv; CONE='cone' in sys.argv; os.environ["SPECTATOR"]="1"
if FLUX: os.environ["D3MULT"]="2"
from cohomology import *
import enum_bv, functools
ren={'w':'z','wb':'zb','mu':'nu','mub':'nub'}; prim=set(ren.values())
base=lambda n: n[1] if n[0]=='*' else n[0]
def names(k):
    return [n for i,n in enumerate(B) for _ in range(k[0][i])]+[n for i,n in enumerate(F) if k[1]>>i&1]
Sp={}
for k,c in S0.items():
    ns=names(k); h=sum(base(n) in ren for n in ns)
    if h:
        assert h==2; x=one
        for n in ns:
            if base(n) in ren: n=('*',ren[n[1]])+n[2:] if n[0]=='*' else (ren[n[0]],)+n[1:]
            x=mul(x,var(n))
        Sp=add_(Sp,x,c)
src={'X':'ph','la':'ps','D':'F','c':'c3'}
if FLUX:    # the spectator sees the true fields X+phi, la+psi, D+F, c+c3
    T={}
    for k,c in Sp.items():
        x=one
        for m in names(k): x=mul(x,add_(var(m),var((src[m[0]],)+m[1:])) if m[0] in src else var(m))
        T=add_(T,x,c)
    Sp=T
bil=lambda x:{k:v for k,v in x.items() if sum(base(n) in prim for n in names(k))==2}
fp=[f for f in fields if f[0] in prim]; fu=[f for f in fields if f[0] not in prim]
def br(x,y,fs):
    r={}
    for f in fs:
        s=anti[f]
        for a,b,sg in ((dr(x,f),dl(y,s),1),(dr(x,s),dl(y,f),-1)):
            if a and b: r=add_(r,mul(a,b),sg)
    return r
Qs={}
if FLUX:
    for n in B+F:
        if n[0] in('ph','ps','c3'):
            sname={'ph':'X','ps':'la','c3':'c'}[n[0]]; x={}
            for k,c in br(S0,var((sname,)+n[1:]),fu).items():
                y=one
                for m in names(k): y=mul(y,var((src.get(m[0],m[0]),)+m[1:]) if m[0]!='g' else var(m))
                x=add_(x,y,c)
            Qs[n]=x
def sS(x): # source variation of a polynomial
    r={}
    for m,c in x.items(): r=add_(r,apply(Qs,1,m),c)
    return r
# spectator-bilinear part of the master equation: 2 (S0,S')_u + (S',S')_p = 0
assert not add_(add_(br(S0,Sp,fu),add_(br(Sp,S0,fu),br(Sp,Sp,fp))),sS(Sp),2); print("bilinear master equation OK,",len(Sp),"terms")
Qi={}
for n in B+F:
    x=br(Sp,var(n),fp) if base(n) in prim else br(S0,var(n),fu)
    if n in Qs: x=Qs[n]
    if x: Qi[n]=x
@functools.lru_cache(None)
def dm(m): return apply(Qi,1,m)
def dd(x):
    r=defaultdict(int)
    for m,c in x.items():
        for k,v in dm(m).items(): r[k]+=c*v
    return {k:v%P for k,v in r.items() if v%P}
def sp_contents(w2,gh):
    """contents with exactly two spectator letters"""
    ps=[s for s in enum_bv.sp if base(s) in prim]; us=[s for s in enum_bv.sp if base(s) not in prim and s!=('g',)]; out=[]
    import itertools as it
    for a,b in it.combinations_with_replacement(ps,2):
        ia,ib=info[spec[a][0]],info[spec[b][0]]
        if ia[3]+ib[3]: continue
        head=[(a,2)] if a==b else [(a,1),(b,1)]
        def rec(i,left,g,ch,cur):
            if left<0: return
            if i==len(us):
                ng=gh-g
                if left==0 and ch==0 and ng>=0: out.append(tuple(head+cur+([(('g',),ng)] if ng else [])))
                return
            par,w,gg,c,_,_=info[spec[us[i]][0]]; eff=w+gg; k=0; mx=len(spec[us[i]]) if par else 99
            while k<=mx and k*eff<=left: rec(i+1,left-k*eff,g+k*gg,ch+k*c,cur+([(us[i],k)] if k else [])); k+=1
        rec(0,w2+gh-ia[1]-ib[1]-ia[2]-ib[2],ia[2]+ib[2],0,[])
    return out
def sp_space(w2,gh): return [x for c in sp_contents(w2,gh) for x in invariants(c)]
ibs=[i for i,n in enumerate(B) if base(n) in('ph','ps','F','c3')]; fbs=sum(1<<i for i,n in enumerate(F) if base(n) in('ph','ps','F','c3'))
nbs=[i for i,n in enumerate(B) if base(n) in ren]; nfs=sum(1<<i for i,n in enumerate(F) if base(n) in ren); gi=bi[('gs',)]
def forbidden(k): return k[0][gi]==0 and (k[1]&fbs or any(k[0][i] for i in ibs)) and not(k[1]&nfs or any(k[0][i] for i in nbs))
@functools.lru_cache(None)
def tm(m):
    x=one
    for q in names(m): x=mul(x,add_(var(q),var((src[q[0]],)+q[1:]),-1) if q[0] in src else var(q))
    return x
def true(x):
    r=defaultdict(int)
    for m,c in x.items():
        for k,v in tm(m).items(): r[k]+=c*v
    return {k:v%P for k,v in r.items() if v%P}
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
gix={bi[('g',a,A)]:(a,A) for a in range(2) for A in range(4)}
def sg(x):
    """restriction to the cone"""
    r=defaultdict(int)
    for (b,f),c in x.items():
        st=[0]*6; bb=list(b)
        for i,(a,A) in gix.items(): st[a]+=b[i]; st[2+A]+=b[i]; bb[i]=0
        r[(tuple(bb)+tuple(st),f)]+=c
    return {k:v%P for k,v in r.items() if v%P}
def cone():
    A,Bs=sp_space(12,-1),sp_space(12,0); n=len(Bs); dA=[sg(dd(x)) for x in A]; dB=[sg(dd(x)) for x in Bs]
    rA=cm(dA,len(dA)+30,1).rank(); r0=cm([sg(x) for x in Bs],n+30,5).rank(); M2=cm(dB,n+30,2)
    h=r0-M2.rank()-rA; print("cone: cochains",r0,"exact",rA,"classes without the disk rule",h)
    M1=cm([sg({k:v for k,v in true(x).items() if forbidden(k)}) for x in Bs],n+30,3); M=flint.nmod_mat(2*(n+30),n,P)
    for i in range(n+30):
        for j in range(n): M[i,j]=M1[i,j]; M[i+n+30,j]=M2[i,j]
    N,r=M.nullspace(); vec=[]
    for c in range(r):
        x={}
        for j in range(n):
            v=int(N[j,c])
            if v: x=add_(x,Bs[j],v)
        vec.append(sg(x))
    new=cm(dA+vec,len(dA)+r+30,4).rank()-rA; print("cone classes obeying the disk rule",new); assert h==2 and new==0
if __name__=="__main__" and CONE: cone()
elif __name__=="__main__":
    res={}
    for w2 in ((12,) if FLUX else (4,8,12)):
        A,Bs=sp_space(w2,-1),sp_space(w2,0); print("dims",len(A),len(Bs),flush=True)
        dA=[dd(x) for x in A]; dB=[dd(x) for x in Bs]
        for x in dA[:60]: assert not dd(x)
        rA=cm(dA,len(dA)+30,1).rank(); M2=cm(dB,len(Bs)+30,2); rB=M2.rank(); h=len(Bs)-rA-rB; res[w2]=h
        print(f"weight {w2//2} classical: ranks {rA},{rB} H^0={h}",flush=True)
        if FLUX:
            assert not any(forbidden(k) for k in true(Sp))
            n=len(Bs); M1=cm([{k:v for k,v in true(x).items() if forbidden(k)} for x in Bs],n+30,3); M=flint.nmod_mat(2*(n+30),n,P)
            for i in range(n+30):
                for j in range(n): M[i,j]=M1[i,j]; M[i+n+30,j]=M2[i,j]
            N,r=M.nullspace(); vec=[]
            for c in range(r):
                x={}
                for j in range(n):
                    v=int(N[j,c])
                    if v: x=add_(x,Bs[j],v)
                vec.append(x)
            new=cm(dA+vec,len(dA)+r+30,4).rank()-rA; print("closed and obeying the disk rule",r,"nontrivial",new); assert new==0
    if not FLUX: assert res=={4:0,8:1,12:0}
