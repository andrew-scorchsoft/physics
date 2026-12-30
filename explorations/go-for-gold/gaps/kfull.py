"""Coarseness over the WHOLE charge lattice for (heterotic on T^4) x S^1 twisted by each of the 42 Conway classes.
Tree level.  A charge Q lies in a class c=(sector j, momentum phase y, gamma in I*/I).  A state in class c has
m^2 = Q_R^2+2N_R = Q_L^2+2Delta.  Delta takes values E_j + p_perp^2/2 + oscillators.  A charge with Q_L^2>Q_R^2 (or null) has a
superextremal particle iff its class contains a state with Delta<=0.  Coarseness = least k with k*(every class) light.
This script finds, for every proper divisor k of N, a class c whose multiple k*c has NO state with Delta<=0 (a witness; exact).
usage: kfull.py reps.npz [out]"""
import numpy as np, sys, itertools, json
from fractions import Fraction as F
from math import gcd, lcm
from cypari import pari
from sympy import Matrix
from shapes import shapes, name, info
pari.allocatemem(2*10**9)
R=np.load(sys.argv[1]);Gr=R['Gr']
def pm(A): return pari.matrix(len(A),len(A[0]),[int(x) for r in A for x in r])
def np_(P): r,c=int(P.nrows()),int(P.ncols());return np.array([[int(P[i,j]) for j in range(c)] for i in range(r)],dtype=object).reshape(r,c)
def intker(A):   # rows x with xA=0, primitive
    K=pari.matkerint(pm(A).mattranspose());return np_(K).T if int(K.ncols()) else np.zeros((0,len(A)),dtype=object)
def frac_inv(G): return [[F(int(x.numerator()),int(x.denominator())) for x in row] for row in [[(pm(G)**-1)[i,j] for j in range(len(G))] for i in range(len(G))]]
def powshape(m,d):
    o={}
    for a,c in m.items(): g=gcd(a,d);o[a//g]=o.get(a//g,0)+c*g
    return {a:c for a,c in o.items() if c}
def oscsums(O,mx):
    modes={F(i,e) for e in O for i in range(1,e+1) if gcd(i,e)==1}
    S={F(0)};fr={F(0)}
    while fr:
        fr={s+x for s in fr for x in modes if s+x<=mx}-S;S|=fr
    return S
def run(m):
    q=name(m)
    if q not in R: return None
    T=R[q].astype(object);I24=np.eye(24,dtype=object);inf=info(m);N,lam=inf['N'],inf['lam'];Nh=N*lam
    BI=intker(T-I24);GI=BI@Gr@BI.T;r=len(BI);GIi=np.array(frac_inv(GI),dtype=object)
    D,U,V=None,None,None
    sm=pari.matsnf(pm(GI),1);U,V,S=np_(sm[0]),np_(sm[1]),np_(sm[2]);s=[abs(int(S[i,i])) for i in range(r)]
    cls=lambda y:tuple(int(t)%k for t,k in zip(y@V,s))
    Vi=np.array(frac_inv(V),dtype=object)
    qf=lambda c:(lambda y:sum(y[i]*GIi[i,j]*y[j] for i in range(r) for j in range(r))/2)(np.array(c,dtype=object)@Vi)
    allg=list(itertools.product(*[range(k) for k in s]));qg={c:F(qf(c))%1 for c in allg}
    avail={}
    for d in [t for t in range(1,N+1) if N%t==0]:
        md=powshape(m,d) if d<N else {1:24};di=info(md);E=di['E'];O=di['O']
        P=I24
        for _ in range(d): P=P@T
        Md=intker(P-I24) if d<N else I24
        # K = Md intersect I^perp
        K=intker(Md@Gr@BI.T);K=K@Md if len(K) else np.zeros((0,24),dtype=object)
        osc=oscsums(O,-E);av={}
        def add(base,span,pn):
            for a in span:
                g=tuple((x+y)%k for x,y,k in zip(base,a,s))
                for o in osc:
                    if E+pn/2+o<=0: av.setdefault(g,set()).add(E+pn/2+o)
        if len(K)==0:
            avail[d]={g:{E+o for o in osc} for g in allg};continue
        GK=K@Gr@K.T;C=(Gr@K.T)                  # v -> z=vC
        ker=intker(C);A={tuple([0]*r)};gens=[cls(x@Gr@BI.T) for x in ker]
        fr=set(A)
        while fr:
            fr={tuple((x+y)%k for x,y,k in zip(a,g,s)) for a in fr for g in gens}-A;A|=fr
        h=pari.matsnf(pm(C),1)                   # U C V = S (24 x rk, unimodular image)
        # right inverse: rows W with W C = 1
        W=np_(pari.matinverseimage(pm(C).mattranspose(),pari.matid(len(K)))) if False else None
        H=pari.mathnf(pm(C).mattranspose(),1);Hm,Um=np_(H[0]),np_(H[1]);assert (Hm==np.eye(len(K),dtype=object)).all()
        W=Um[:,-len(K):].T;assert ((W@C)==np.eye(len(K),dtype=object)).all()
        GKi=pm(GK)**-1;den=int(GKi.denominator());bound=int(F(-2*E*den))
        add(tuple([0]*r),A,F(0))
        if bound>0:
            M=np_(pari.qfminim(GKi*den,bound,pari('10^7'),2)[2]).T
            Gd=np_(GKi*den)
            if len(M):
                nn=np.einsum('ij,jk,ik->i',M.astype(float),Gd.astype(float),M.astype(float)).round().astype(int)
                Y=(M.astype(np.int64)@(W@Gr@BI.T@V).astype(np.int64))%np.array(s)
                pairs={(tuple(map(int,y)),int(n)) for y,n in zip(Y,nn)}|{(tuple(map(int,(-y)%np.array(s))),int(n)) for y,n in zip(Y,nn)}
                for g,n in pairs: add(g,A,F(n,den))
        avail[d]=av
    n1=int((-inf['E']*Nh)%lam) if lam>1 else 0
    zero=tuple([0]*r)
    wit={}
    def light(j,y,g,x):          # class of charge (sector j, phase y, gamma g) with Q^2/2=x mod 1; generous where phases are unclear
        dd=gcd(j%N,N)
        if j%Nh==0 and g==zero: return N//gcd(N,y%N) in inf['O']   # exact: pure circle momentum
        D=(-x)%1;D=D-1 if D>0 else D
        a=avail[dd].get(g,());return D in a or (D==0 and F(-1) in a)
    stat=[0,0];badnull={}
    for k in [t for t in range(1,N) if N%t==0]:
        for j in range(Nh):
            if k in wit and k>1: break
            for g in allg:
                kg=tuple((k*t)%u for t,u in zip(g,s))
                for y in range(N):
                    x=(F(j*j*n1,Nh)+F(j*y,N)+qg[g])%1
                    L=light(k*j,k*y,kg,k*k*x)
                    if k==1: stat[0]+=1;stat[1]+=not L
                    if not L:
                        wit.setdefault(k,(j,y,g,str(x)))
                        if x==0: badnull.setdefault(k,(j,y,g))
                    if k>1 and k in wit and k in badnull: break
    low=next(k for k in range(1,N+1) if N%k==0 and (k==N or k not in wit))
    lown=next(k for k in range(1,N+1) if N%k==0 and (k==N or k not in badnull))
    return dict(shape=q,N=N,lam=lam,rank=r,disc=int(np.prod(s,dtype=object)),k_low=low,k_null_low=lown,fail_low=stat[1]/stat[0],witness={str(k):str(v) for k,v in wit.items()})
if __name__=="__main__":
    out=[]
    for m in sorted(shapes,key=lambda m:info(m)['fix']):
        i=info(m)
        if i['N']==1: continue
        if len(sys.argv)>3 and name(m) not in sys.argv[3:]: continue
        x=run(m)
        if x is None: print('no rep',name(m));continue
        print({k:v for k,v in x.items() if k!='witness'},flush=True);out.append(x)
    if len(sys.argv)>2: json.dump(out,open(sys.argv[2],'w'),indent=0)
