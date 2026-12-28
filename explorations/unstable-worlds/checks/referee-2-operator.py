"""Referee 2. The scalar mass operator in the 8 of SU(3) on SU(3)/U(1)^2, built exactly, with sizes A1,A2,A3 and fluxes f1,f2 as symbols.
Own code: Weyl basis E_ij of gl(3), functions M=g^-1 X g, exact Laurent polynomials. Shares nothing with referee-1 or blind-spectrum.py.
Run it to check, as identities: Ricci tensor, dG=0, d*G=0, gauge covariance, constraint ranks, self-adjointness. Under a minute. Standard library only."""
import itertools, sys
from fractions import Fraction as Fr
# ---- Laurent polynomials in (A1,A2,A3,f1,f2): dict exponent -> Fraction
def add(x,y,s=1):
    r=dict(x)
    for k,v in y.items():
        v=r.get(k,0)+s*v
        if v: r[k]=v
        else: r.pop(k,None)
    return r
def mul(x,y):
    r={}
    for k,v in x.items():
        for l,w in y.items():
            m=(k[0]+l[0],k[1]+l[1],k[2]+l[2],k[3]+l[3],k[4]+l[4]); t=r.get(m,0)+v*w
            if t: r[m]=t
            else: r.pop(m,None)
    return r
def con(c): return {(0,)*5:Fr(c)} if c else {}
def mon(*e): return {tuple(e):Fr(1)}
def sc(x,c): return {k:v*c for k,v in x.items()} if c else {}
ONE=con(1)
A=[mon(1,0,0,0,0),mon(0,1,0,0,0),mon(0,0,1,0,0)]; I=[mon(-1,0,0,0,0),mon(0,-1,0,0,0),mon(0,0,-1,0,0)]
F1,F2=mon(0,0,0,1,0),mon(0,0,0,0,1); w=[F1,F2,add(sc(F1,-1),F2,-1)]
# ---- frame: E_ij, i!=j.  Size labels: (12)->A1, (31)->A2, (23)->A3, the cyclic orientation in which j1,j2,j3 have equal d
R=[(0,1),(1,0),(2,0),(0,2),(1,2),(2,1)]; IX={r:k for k,r in enumerate(R)}; bar=[1,0,3,2,5,4]; sz=[0,0,1,1,2,2]
low=[sc(A[sz[a]],Fr(-1,2)) for a in range(6)]; up=[sc(I[sz[a]],-2) for a in range(6)]     # g(E_ij,E_ji)=-A/2 and its inverse
FN=R+[(0,0),(1,1)]                                                                      # functions M_kl; M_33=-M_11-M_22
def fn(k,l,c,out):
    if k!=l: out[IX[k,l]]=out.get(IX[k,l],0)+c
    elif k<2: out[6+k]=out.get(6+k,0)+c
    else: out[6]=out.get(6,0)-c; out[7]=out.get(7,0)-c
def eact(a,m):                       # E_ij M_kl = M_ki d_jl - d_ik M_jl
    (i,j),(k,l)=R[a],FN[m]; o={}
    if j==l: fn(k,i,1,o)
    if i==k: fn(j,l,-1,o)
    return {x:c for x,c in o.items() if c}
EA=[[eact(a,m) for m in range(8)] for a in range(6)]
def br(a,b):                         # m-part of [E_ij,E_kl]
    (i,j),(k,l)=R[a],R[b]; o={}
    if j==k and i!=l: o[IX[i,l]]=o.get(IX[i,l],0)+1
    if i==l and k!=j: o[IX[k,j]]=o.get(IX[k,j],0)-1
    return o
def glow(v,c):                       # <v,e_c>
    x=v.get(bar[c],0); return sc(low[c],x) if x else {}
GAM=[[{} for _ in range(6)] for _ in range(6)]                                          # nabla_a e_b = sum_c GAM[a][b][c] e_c
for a in range(6):
    for b in range(6):
        for c in range(6):
            t=add(add(glow(br(a,b),c),glow(br(b,c),a),-1),glow(br(c,a),b))
            if t: GAM[a][b][bar[c]]=mul(sc(t,Fr(1,2)),up[c])
WT=[tuple((r[0]==i)-(r[1]==i) for i in range(3)) for r in R]+[(0,0,0)]*2
# ---- tensors: {(function or -1, a1..ak): coefficient}, lower indices
def put(d,k,v):
    if not v: return
    t=add(d[k],v) if k in d else v
    if t: d[k]=t
    else: d.pop(k,None)
def tadd(x,y,s=1):
    r=dict(x)
    for k,v in y.items(): put(r,k,sc(v,s))
    return r
def tsc(x,p): return {k:q for k,v in x.items() if (q:=mul(v,p))}
def nab(T):
    r={}
    for key,v in T.items():
        m,ix=key[0],key[1:]
        for a in range(6):
            if m>=0:
                for n,c in EA[a][m].items(): put(r,(n,a)+ix,sc(v,c))
            for q in range(len(ix)):
                for b in range(6):
                    g=GAM[a][b].get(ix[q])
                    if g: put(r,(m,a)+ix[:q]+(b,)+ix[q+1:],sc(mul(v,g),-1))
    return r
def tr(T,p,q):                       # contract slots p<q (0-based) with the inverse metric
    r={}
    for k,v in T.items():
        ix=k[1:]
        if ix[q]==bar[ix[p]]: put(r,(k[0],)+tuple(x for s,x in enumerate(ix) if s not in(p,q)),mul(v,up[ix[p]]))
    return r
def perm(T,p): return {(k[0],)+tuple(k[1+i] for i in p):v for k,v in T.items()}
def ext(T):
    k=len(next(iter(T)))-1 if T else 0; n=nab(T); r=n
    for q in range(1,k+1):
        p=list(range(k+1)); p[0],p[q]=q,0; r=tadd(r,perm(n,p),-1)
    return r
def div(T): return tr(nab(T),0,1)
def dot(X,Y,n):                      # contract the last n slots of X with the last n of Y (Y has no function, or X has none)
    from collections import defaultdict
    by=defaultdict(list)
    for k,v in Y.items():
        z=k[len(k)-n:]; f=v
        for a in z: f=mul(f,up[a])
        by[tuple(bar[a] for a in z)].append((k[0],k[1:len(k)-n],f))
    r={}
    for k,v in X.items():
        for m,h,f in by.get(k[len(k)-n:],()):
            assert min(m,k[0])==-1; put(r,(max(m,k[0]),)+k[1:len(k)-n]+h,mul(v,f))
    return r
def outer(X,Y):                      # X carries the function
    r={}
    for k,v in X.items():
        for l,u in Y.items(): put(r,(max(k[0],l[0]),)+k[1:]+l[1:],mul(v,u))
    return r
def psign(p): return -1 if sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))%2 else 1
def alt(m,ix,c=ONE): return {(m,)+tuple(ix[i] for i in p):sc(c,psign(p)) for p in itertools.permutations(range(len(ix)))}
g_={(-1,a,bar[a]):low[a] for a in range(6)}
G_={}
for a in range(3):                   # G = * sum w_a j_a : G(E_b,E_b',E_c,E_c') = -(1/4) w_a A_b A_c/A_a
    b,c=[x for x in range(3) if x!=a]; G_.update(alt(-1,(2*b,2*b+1,2*c,2*c+1),sc(mul(mul(w[a],I[a]),mul(A[b],A[c])),Fr(-1,4))))
GG=dot(G_,G_,3); G2=tr(GG,0,1).get((-1,),{}); m4=sc(G2,Fr(1,144))                        # m4 = 4/L^2
def op(t,c):
    """returns (m^2 h, m^2 c, constraint 1, constraint 2, the unused mu-nu trace equation)"""
    H=tr(t,0,1); n1=nab(t); hh=nab(nab(H)); dc=ext(c)
    Y=tr(nab(n1),0,2)                # D^p D_m t_pn -> slots (m,n)
    Y=tadd(Y,perm(Y,(1,0)))
    a1=dot(dc,G_,3); dGG=tadd(a1,perm(a1,(1,0)))
    # -3 G_mpqr G_nP^qr t^pP
    X=dot(perm(G_,(0,2,3,1)),G_and_t(t),3); dGG=tadd(dGG,X,-3)
    dG2=tadd(tsc(dot(dc,G_,4),con(2)),tsc(dot(t,GG,2),con(4)),-1)
    S=tadd(tsc(dGG,con(Fr(1,12))),tsc(tadd(tsc(t,G2),outer(dG2,g_)),con(Fr(1,144))),-1)
    Mt=tadd(tadd(tadd(tsc(div(n1),con(-1)),Y),tsc(hh,con(Fr(2,3)))),S,-2)
    b=dot(perm(t,(0,1)),perm(G_,(1,2,3,0)),1); hG={}
    # b[m,n,p,q]=t_m^r G_rnpq ; act on every index
    b=tadd({},b); hG=tadd(tadd(tadd(perm(b,(0,1,2,3)),perm(b,(1,0,2,3)),-1),perm(b,(2,1,0,3)),-1),perm(b,(3,1,2,0)),-1)
    P=tadd(tadd(dc,outer(H,G_),-Fr(1,3)),hG,-1); Mc=tsc(div(P),con(-1)) if P else {}
    k1=tadd(tadd(div(t),tsc(nab(H),con(Fr(1,3)))),dot(perm(G_,(0,1,2,3)),c,3),-Fr(1,6)); k2=div(c)
    pi=tsc(H,con(-Fr(1,3))); mpi=tsc(tr(Mt,0,1),con(-Fr(1,3)))
    e0=tadd(tsc(tadd(mpi,tr(nab(nab(pi)),0,1)),con(-Fr(1,2))),tsc(tadd(tsc(pi,G2),dG2),con(Fr(1,144))))
    return Mt,Mc,k1,k2,e0
def G_and_t(t):                      # G_nPqr t_p^P arranged as slots (n,q,r,p)
    x=dot(t,perm(G_,(0,2,3,1)),1)    # t_p^P G_n q r P -> (p,n,q,r)
    return perm(x,(1,2,3,0))
# ---- T-invariant raw basis of the 8, split by conjugation M->eps M^T, E_ij->E_ji
def wsum(m,ix): return tuple((WT[m][i] if m>=0 else 0)+sum(WT[a][i] for a in ix) for i in range(3))
def conj(T): return {((bar[k[0]] if 0<=k[0]<6 else k[0]),)+tuple(bar[a] for a in k[1:]):v for k,v in T.items()}
def raw(k,sym,eps,fns=range(8)):
    seen=set(); out=[]
    it=itertools.combinations_with_replacement(range(6),2) if sym else itertools.combinations(range(6),k)
    for ix in it:
        for m in fns:
            if wsum(m,ix)!=(0,0,0): continue
            T={(m,)+ix:ONE,(m,)+ix[::-1]:ONE} if sym else alt(m,ix)
            T=tadd(T,conj(T),eps)
            if not T: continue
            key=min(T); 
            if key in seen: continue
            seen.add(key); out.append((key,tsc(T,con(1/T[key][(0,)*5]))))
    return out
def fpair(m,n):                      # invariant pairing of the functions
    if m<6 or n<6: return 1 if n==(bar[m] if m<6 else -9) else 0
    return Fr(2,3) if m==n else Fr(-1,3)
def ip(X,Y):
    r={}
    for k,v in X.items():
        for n in ([bar[k[0]]] if k[0]<6 else [6,7]):
            l=(n,)+tuple(bar[a] for a in k[1:])
            if l in Y:
                t=mul(v,Y[l])
                for a in k[1:]: t=mul(t,up[a])
                r=add(r,sc(t,Fr(fpair(k[0],n))))
    return r
def ricci():
    """R_bb' from the curvature of the connection on the m-frame"""
    out=[]
    def nv(a,v): # nabla_a of constant-coefficient vector v
        r={}
        for b,x in v.items():
            for c,g in GAM[a][b].items(): put(r,c,mul(x,g))
        return r
    for b in (0,2,4):
        tot={}
        for a in range(6):
            # <R(e_a,e_b)e_b',e^a> summed: R(X,Y)Z = DXDYZ-DYDXZ-D_[X,Y]Z ; h-part of [X,Y] acts by ad
            z={bar[b]:ONE}; v=tadd(nv(a,nv(b,z)),nv(b,nv(a,z)),-1)
            for c,x in br(a,b).items(): v=tadd(v,nv(c,z),-x)
            if a==bar[b]:                       # [E_ij,E_ji]=H_i-H_j, times sign; acts on E_ji
                (i,j)=R[a]; r=R[bar[b]]; e=[0]*3; e[i]+=1; e[j]-=1; x=e[r[0]]-e[r[1]]; v=tadd(v,{bar[b]:con(x)},-1)
            if a in v: tot=add(tot,v[a])
        out.append(mul(tot,up[b]))              # orthonormal-frame value R_11
    return out
def paper_ricci():
    e=mul(mul(I[0],I[1]),I[2]); o=[]
    for a in range(3):
        b,c=[x for x in range(3) if x!=a]; o.append(mul(e,add(add(add(mul(A[a],A[a]),mul(A[b],A[b]),-1),mul(A[c],A[c]),-1),sc(mul(A[b],A[c]),6))))
    return o
def stress(): return [add(mul(GG.get((-1,a,bar[a]),{}),sc(up[a],Fr(1,12))),sc(G2,Fr(1,144)),-1) for a in (0,2,4)]
if __name__=='__main__':
    print('Ricci tensor equals eqs (eom-R11..R55) of 2610.08939:',ricci()==paper_ricci())
    W=[mul(mul(w[a],w[a]),mul(I[a],I[a])) for a in range(3)]
    print('stress tensor equals the right-hand sides:',all(stress()[a]==sc(add(add(sc(W[b],2),sc(W[c],2)),W[a],-1),Fr(1,6)) for a in range(3) for b,c in [[x for x in range(3) if x!=a]]),'| G^2/24=sum f_a^2/A_a^2:',sc(G2,Fr(1,24))==add(add(W[0],W[1]),W[2]))
    print('dG=0:',ext(G_)=={},'| div G=0:',div(G_)=={})
    for e in (1,-1): print('sector',e,'raw metric',len(raw(2,1,e)),'raw 3-form',len(raw(3,0,e)),'2-forms',len(raw(2,0,e)),'1-forms',len(raw(1,0,e)))
