"""Char-0 (integer) certificate from own model; trace relations; Pfaffian-current identity at generic and SINGULAR M; controls."""
import random
from fractions import Fraction
import flint
from susy_full import *
from model import *
p=1000003
c=(1,)*6; y=(16,-8,32,4,-4,1)
Vref={}
for k,v in zip(y,VV): padd(Vref,v,k)
Gref=grad(Vref)
def ratrec(x,p):
    for d in (1,2,3,4,6,8,16):
        n=x*d%p
        if n>p//2: n-=p
        if abs(n)<1000: return Fraction(n,d)
    raise ValueError(x)
K=[r for _,r in weightvecs(basis_null(rank_sparse(rows(c).values(),p),nb*nf,p))]
charges=[]
for r in K:
    ns,inv,ny=solve(c,p,r); n=ns[0]; s=pow(n[ny+5],-1,p)
    rho={k:ratrec(v,p) for k,v in r.items()}
    v=defaultdict(dict)
    for k,val in n.items():
        if k<ny: be,m=inv[k]; v[be][m]=ratrec(val*s%p,p)
    charges.append((rho,v))
# verify over Q, no weight/ansatz assumption
def cubic(rho,cc=c):
    t=defaultdict(Fraction)
    for x,b in zip(cc,BL):
        for (i,f,g),val in b.items():
            for al in range(nf):
                if i*nf+al in rho and len({al,f,g})==3: t[tuple(sorted((al,f,g)))]+=rho[i*nf+al]*val*x*perm_sign([sorted((al,f,g)).index(z) for z in (al,f,g)])
    return {k:v for k,v in t.items() if v},len(t)
def first(rho,v,G,cc=c):
    e=defaultdict(Fraction)
    for kk,val in rho.items():
        i,al=divmod(kk,nf)
        for m,g in G[i].items(): e[al,m]+=val*g
    n=len(e)
    for x,b in zip(cc,BL):
        for (i,al,be),q in b.items():
            for m,q2 in v.get(be,{}).items(): e[al,tuple(sorted(m+(i,)))]-=x*q*q2
    return {k:v for k,v in e.items() if v},len(e)
for a,(rho,v) in enumerate(charges):
    r1,n1=cubic(rho); r2,n2=first(rho,v,Gref); assert not r1 and not r2
    print("charge",a,"rho",len(rho),"v monomials",sum(map(len,v.values())),"cubic eqs",n1,"first-order eqs",n2,"exact over Q OK")
# trace relations: combos of v on rows l_{ad,A,tr}
def tv(v,ad,A): 
    r={}
    for g in (0,3): padd(r,v.get(F['l',ad,A,g],{}))
    return {k:x for k,x in r.items() if x}
def TrW(a_,b_): return {k:v for k,v in tr(W[a_][b_]).items() if v}
Ws={'W00':TrW(0,0),'W01':TrW(0,1),'W11':TrW(1,1)}
def prop(P,Q):
    if set(P)!=set(Q) or not P: return None
    r={Fraction(P[k])/Q[k] for k in P}; return r.pop() if len(r)==1 else None
T=[]
for a,(rho,v) in enumerate(charges):
    for ad in range(2):
        for A in range(4):
            q=tv(v,ad,A)
            if q:
                hit=[(n,prop(q,w)) for n,w in Ws.items() if prop(q,w)]
                T.append((a,ad,A,hit)); 
print("Tr lambda variations (charge, alphadot, A, [Tr W comp, coeff]):"); [print("  ",t) for t in T]
assert all(len(t[3])==1 for t in T)
# FI shift: rho_i d_i TrW_{ab} = M v1 with constant v1 on trace-lambda rows
def fi(rho,P,cc=c):
    g=grad(P); e=defaultdict(Fraction)
    for kk,val in rho.items():
        i,al=divmod(kk,nf)
        for m,x in g[i].items(): e[al,m[0]]+=val*x
    e={k:x for k,x in e.items() if x}
    # solve M v1 = e , v1 constant 72-vector
    keys=set(e); A=defaultdict(lambda:defaultdict(Fraction))
    for x,b in zip(cc,BL):
        for (i,al,be),q in b.items(): A[al,i][be]+=x*q
    allk=sorted(set(A)|keys); M_=flint.fmpq_mat(len(allk),nf+1)
    for r_,k in enumerate(allk):
        for be,q in A[k].items(): M_[r_,be]=flint.fmpq(q.numerator,q.denominator)
        q=e.get(k,Fraction(0)); M_[r_,nf]=flint.fmpq(q.numerator,q.denominator)
    R,rk=M_.rref(); sol={}
    for r_ in range(rk):
        j=next(j for j in range(nf+1) if R[r_,j]!=0); assert j<nf,"inconsistent"
        if R[r_,nf]!=0: sol[fer[j]]=str(R[r_,nf])
    return sol,rk
for n,P in Ws.items(): print("FI shift v1 for charge0",n,fi(charges[0][0],P))
import pickle; pickle.dump([(r,dict(v)) for r,v in charges],open('charges.pkl','wb'))
# ---- Pfaffian current mod P, singular points
P_=2147483629
def pfm(M,q):
    """vectorised exact elimination; q<2^31 so products fit in int64"""
    M=np.array(M,dtype=np.int64)%q; n=len(M); v=1
    for i in range(0,n,2):
        nz=np.nonzero(M[i,i+1:])[0]
        if not len(nz): return 0
        j=i+1+int(nz[0])
        if j!=i+1: v=-v; M[[i+1,j]]=M[[j,i+1]]; M[:,[i+1,j]]=M[:,[j,i+1]]
        d=int(M[i,i+1]); v=v*d%q; di=pow(d,-1,q); a=M[i,i+2:]*di%q; b=M[i+1,i+2:].copy(); a0=M[i,i+2:].copy(); b0=b*di%q
        M[i+2:,i+2:]=(M[i+2:,i+2:]-a[:,None]*b[None,:]%q+b0[:,None]*a0[None,:]%q)%q
    return v%q
def mat(x,cc=c,q=P_):
    M=np.zeros((nf,nf),dtype=np.int64)
    for z,(ii,ff,gg,vv) in zip(cc,FAST): np.add.at(M,(ff,gg),z*vv*np.array(x,dtype=np.int64)[ii]%q)
    return (M%q).tolist()
FAST=[tuple(np.array(t) for t in zip(*[(i,f,g,v) for (i,f,g),v in b.items()])) for b in BL]
def Ncol(x,u,q=P_,cc=c):
    """Pf*M^{-1}u , requires nonsingular"""
    M=mat(x,cc,q); f=pfm(M,q); assert f
    s=flint.nmod_mat(M,q).solve(flint.nmod_mat([[z] for z in u],q)); return f,[int(s[i,0])*f%q for i in range(nf)]
def interp(x,i,u,cc=c,q=P_):
    """polynomial-in-t values of (Pf,N u) at x+t e_i; return value and derivative at t=0"""
    ts=[];val=[]
    t=1
    while len(ts)<38:
        z=list(x); z[i]=(z[i]+t)%q
        try: f,s=Ncol(z,u,q,cc); ts.append(t); val.append([f]+s)
        except AssertionError: pass
        t+=1
    n=len(ts); # lagrange value/derivative at 0
    w0=[0]*n;w1=[0]*n
    for a in range(n):
        den=1;num=1;s=0
        for b in range(n):
            if b!=a: den=den*(ts[a]-ts[b])%q; num=num*(-ts[b])%q; s=(s+pow(-ts[b],-1,q))%q
        w0[a]=num*pow(den,-1,q)%q; w1[a]=w0[a]*s%q
    f0=[sum(w*v[k] for w,v in zip(w0,val))%q for k in range(nf+1)]
    f1=[sum(w*v[k] for w,v in zip(w1,val))%q for k in range(nf+1)]
    return f0,f1
def ev(Pl,x,q=P_):
    s=0
    for m,cf in Pl.items():
        cf=Fraction(cf); t=cf.numerator*pow(cf.denominator,-1,q)
        for i in m: t=t*x[i]%q
        s+=t
    return s%q
def currents(x,charge,row,cc=c,G=Gref,pert=None):
    rho,v=charge; rho=dict(rho)
    if pert: rho[pert]=rho.get(pert,Fraction(0))+1
    u=[0]*nf; u[row]=1
    byb=defaultdict(list)
    for k,z in rho.items(): byb[k//nf].append((k%nf,z.numerator*pow(z.denominator,-1,P_)))
    div=0;fl=0;pf0=None
    for i,l in byb.items():
        f0,f1=interp(x,i,u,cc); pf0=f0[0]
        div+=sum(z*f1[1+al] for al,z in l); fl+=ev(G[i],x)*sum(z*f0[1+al] for al,z in l)
    return div%P_,fl%P_,pf0,ev(v.get(row,{}),x)
if __name__=="__main__":
    random.seed(5); ch=charges[0]; row=next(F['l',ad,A,0] for (a,ad,A,h) in T if a==0)
    def show(n,x):
        rk=flint.nmod_mat(mat(x),P_).rank(); d,fl,pf0,vv=currents(x,ch,row)
        print(f"{n}: rank M={rk} Pf={pf0} divJ={d} dV.J={fl}  Pf*v_row={pf0*vv%P_} sum={(fl+pf0*vv)%P_} diff={(fl-pf0*vv)%P_}")
    x=[random.randrange(-9,10) for _ in range(nb)]; show("generic",x)
    z=list(x)
    for b in bos:
        if b[0] in 'w' or b[0]=='wb': z[B[b]]=0
    
    # at highly singular points use direct deleted-pair Pfaffians (no inverse at all)
    def direct(x,charge,row):
        M=np.array(mat(x)); rho,v=charge; tot=0
        for a in sorted({k%nf for k in rho}):
            if a==row: continue
            keep=[k for k in range(nf) if k not in (a,row)]; lo,hi=sorted((a,row))
            mp=pfm(M[np.ix_(keep,keep)],P_); N=(-1)**(lo+hi)*mp*(1 if a<row else -1)   # (Pf M^-1)_{a,row}
            tot+=N*sum(ev(Gref[k//nf],x)*z.numerator*pow(z.denominator,-1,P_) for k,z in rho.items() if k%nf==a)
        return tot%P_, pfm(M,P_)*ev(v.get(row,{}),x)%P_
    print("direct minors, generic x: dV.J, Pf*v =",direct(x,ch,row)); 
    for nm,zero in (("w=0",("w","wb")),("a=0",("a",)),("X=0",("X",))):
        z=[0 if b[0] in zero else t for b,t in zip(bos,x)]; print("direct minors at",nm,"rank",flint.nmod_mat(mat(z),P_).rank(),direct(z,ch,row))
    # codim-1 singular point: solve Pf(x+t e)=0 by search on t in F_q root of the polynomial
    e=B['X',0,0]; 
    ts=list(range(40)); vals=[]
    for t in ts:
        zz=list(x); zz[e]+=t; vals.append(pfm(mat(zz),P_))
    A_=flint.nmod_mat([[pow(t,j,P_) for j in range(40)] for t in ts],P_); co=A_.solve(flint.nmod_mat([[v] for v in vals],P_))
    pol=flint.nmod_poly([int(co[j,0]) for j in range(40)],P_); rts=[-int(f.coeffs()[0])%P_ for f,_ in pol.factor()[1] if f.degree()==1]
    print("Pf along line degree",pol.degree(),"roots in F_q",len(rts))
    if rts: zz=list(x); zz[e]=(zz[e]+rts[0])%P_; show("Pf=0 root (generic singular)",zz)
    print("NEG perturbed rho:",currents(x,ch,row,pert=B['w',0,0]*nf+F['t',0,0,0])[0:1],"(divJ, should be nonzero)")
    r2,_=first(ch[0],ch[1],Gref,(-1,1,1,1,1,1)); print("NEG flip lambda-lambda sign, same rho,v: violated first-order eqs",len(r2))
