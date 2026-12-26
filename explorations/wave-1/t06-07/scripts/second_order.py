"""Second order in the tide, in true fractions: does the corrected horizon need a logarithm?

Electric extremal hole (r_h=1), Lagrangian R - F^2 + eps*O, one even l=2 tide of size u.
Written separately from engine.cpp, static_check.py and referee/. It uses the static split
  ds^2 = -N^2 dt^2 + gamma_ij dx^i dx^j,  A = psi dt,  coordinates (y, x=cos theta, phi),
where E_i = d_i psi/N, S = -E.E, C_ij = tracefree part of (Ric3_ij + D_iD_jN/N)/2 (electric Weyl tensor),
  tr(W+W+) = 4 C_ij C^ij,   F+W+W+F+ = -4 E^i C_ij C^jk E_k.
Every field is a sum of powers of y. A field at relative power g is paired with a test function at -1-g, so the
1/y term of the Lagrangian, integrated over the sphere, is the field equation. Nothing is rounded.
Orders kept: u^2, eps^1 and one step (lam^1) away from the throat, which is exactly where y^3 log y can appear.
The argument that turns these numbers into a statement about horizons is Lemma 3 and Theorem B of PROOF.md.
"""
import sys, itertools
from fractions import Fraction as Q
import numpy as np
NN=11; X=[Q(2*i-NN+1,NN+1) for i in range(NN)]          # nodes; exact for polynomials of degree < NN (the integrand has degree <= 8)
def solve(A,b):
    """exact elimination; returns (one solution, null space, consistent?)"""
    m=len(A); n=len(A[0]); M=[list(map(Q,A[i]))+[Q(b[i])] for i in range(m)]; piv=[]; r=0
    for c in range(n):
        k=next((i for i in range(r,m) if M[i][c]!=0),None)
        if k is None: continue
        M[r],M[k]=M[k],M[r]; q=M[r][c]; M[r]=[v/q for v in M[r]]
        for i in range(m):
            if i!=r and M[i][c]!=0: q=M[i][c]; M[i]=[v-q*w for v,w in zip(M[i],M[r])]
        piv.append(c); r+=1
    ok=all(M[i][n]==0 for i in range(r,m)); s=[Q(0)]*n
    for i,c in enumerate(piv): s[c]=M[i][n]
    null=[]
    for c in range(n):
        if c not in piv:
            v=[Q(0)]*n; v[c]=Q(1)
            for i,p in enumerate(piv): v[p]=-M[i][c]
            null.append(v)
    return s,null,ok
WT=solve([[x**k for x in X] for k in range(NN)],[Q(2,k+1) if k%2==0 else 0 for k in range(NN)])[0]
arr=lambda v: np.array(v,dtype=object)
def leg(l):
    """P_l and three derivatives at the nodes"""
    p=[[Q(1)],[Q(0),Q(1)]]
    for n in range(1,l+1):
        a=[Q(0)]+[Q(2*n+1,n+1)*c for c in p[n]]; b=p[n-1]; p.append([c-(Q(n,n+1)*b[i] if i<len(b) else 0) for i,c in enumerate(a)])
    c=p[l]; out=[]
    for _ in range(5): out.append(arr([sum((q*x**i for i,q in enumerate(c)),Q(0)) for x in X])); c=[i*q for i,q in enumerate(c)][1:] or [Q(0)]
    return out
XX=arr(X); W2=1-XX*XX
def prod(a,b): return [a[0]*b[0],a[1]*b[0]+a[0]*b[1],a[2]*b[0]+2*a[1]*b[1]+a[0]*b[2]]
ONE=[XX*0+1,XX*0,XX*0]; SI=[W2,-2*XX,XX*0-2]; IS=[1/W2,2*XX/W2**2,2/W2**2+8*XX*XX/W2**3]
def shapes(l):
    """fields: (name, base power of y, angular function with two x-derivatives)"""
    P=leg(l); f=P[:3]; L=l*(l+1); w=[XX*P[1]-Q(L,2)*P[0],P[1]+XX*P[2]-Q(L,2)*P[1],2*P[2]+XX*P[3]-Q(L,2)*P[2]]
    b=[[('N',1,f)],[('A',1,f)],[('yy',-2,f)],[('xx',0,prod(f,IS)),('pp',0,prod(f,SI))]]
    if l: b+=[[('yx',-1,P[1:4])],[('xx',0,prod(w,IS)),('pp',0,[-q for q in prod(w,SI)])]]
    return b
class Num:
    """polynomial in u,eps,lam (truncated), plus a first-order part for each test function; values at all nodes"""
    __slots__=('a','t'); K=(2,1,1); nt=0; tab=None
    def __init__(s,a,t): s.a=a; s.t=t
    @classmethod
    def setup(c,K,nt):
        c.K=K; c.nt=nt; c.keys=list(itertools.product(*[range(k+1) for k in K])); ix={k:i for i,k in enumerate(c.keys)}
        c.ix=ix; c.tab=[(i,j,ix[z]) for i,x in enumerate(c.keys) for j,y in enumerate(c.keys) for z in [tuple(p+q for p,q in zip(x,y))] if z in ix]
    @classmethod
    def zero(c): return c([None]*len(c.keys),[[None]*len(c.keys) for _ in range(c.nt)])
    def put(s,key,v,test=None):
        L=s.a if test is None else s.t[test]; i=s.ix[key]; L[i]=v if L[i] is None else L[i]+v
    @staticmethod
    def _add(x,y,g=1): return [q if p is None and g==1 else (None if q is None else g*q) if p is None else p if q is None else p+g*q for p,q in zip(x,y)]
    def __add__(s,o):
        if not isinstance(o,Num): r=Num(list(s.a),s.t); r.a[0]=XX*0+o if r.a[0] is None else r.a[0]+o; return r
        return Num(s._add(s.a,o.a),[s._add(x,y) for x,y in zip(s.t,o.t)])
    __radd__=__add__
    def scale(s,c): return Num([None if q is None else c*q for q in s.a],[[None if q is None else c*q for q in t] for t in s.t])
    def __neg__(s): return s.scale(-1)
    def __sub__(s,o): return s+(-o)
    @classmethod
    def _mul(c,x,y,out):
        for i,j,k in c.tab:
            if x[i] is not None and y[j] is not None: v=x[i]*y[j]; out[k]=v if out[k] is None else out[k]+v
        return out
    def __mul__(s,o):
        if not isinstance(o,Num): return s.scale(o)
        n=len(s.keys)
        return Num(s._mul(s.a,o.a,[None]*n),[s._mul(s.a,q,s._mul(p,o.a,[None]*n)) for p,q in zip(s.t,o.t)])
    __rmul__=__mul__
    def split(s): r=Num(list(s.a),s.t); r.a[0]=None; return r
    def inv(s):
        c=1/s.a[0]; h=s.split()*c; r=Num.zero()+1; pw=r
        for _ in range(sum(s.K)+1): pw=-(pw*h); r=r+pw
        return r*c
    def sqrt(s,root):
        h=s.split()*(1/s.a[0]); r=Num.zero()+1; pw=r; c=Q(1)
        for k in range(1,sum(s.K)+2): c=c*(Q(1,2)-k+1)/k; pw=pw*h; r=r+pw*c
        return r*root
class Fields:
    def __init__(s): s.d={k:[Num.zero() for _ in range(6)] for k in ('N','A','yy','yx','xx','pp')}   # value, d_y, d_x, d_yy, d_yx, d_xx
    def add(s,name,p,T,c,key,test=None):
        z=Num.zero
        for q,(m,Th) in zip(s.d[name],((1,T[0]),(p,T[0]),(1,T[1]),(p*(p-1),T[0]),(p,T[1]),(1,T[2]))): q.put(key,c*m*Th,test)
def background(F):
    n=Num.K[2]
    for k in range(n+1):
        F.add('N',1+k,ONE,Q((-1)**k),(0,0,k)); F.add('A',1+k,ONE,Q((-1)**k),(0,0,k))
        c=(1,2,1)[k]; F.add('yy',-2+k,ONE,Q(c),(0,0,k)); F.add('xx',k,IS,Q(c),(0,0,k)); F.add('pp',k,SI,Q(c),(0,0,k))
def geometry(F):
    N=F.d['N']; A=F.d['A']; G=F.d; z=Num.zero(); nm=[['yy','yx',None],['yx','xx',None],[None,None,'pp']]
    g=lambda i,j:G[nm[i][j]][0] if nm[i][j] else None
    D1=lambda q,i:q[1+i] if i<2 else None
    D2=lambda q,i,j:q[3+i+j] if i<2 and j<2 else None
    det2=g(0,0)*g(1,1)-g(0,1)*g(0,1); di=det2.inv(); gi=[[g(1,1)*di,-(g(0,1)*di),None],[-(g(0,1)*di),g(0,0)*di,None],[None,None,g(2,2).inv()]]
    def acc(*t):
        r=None
        for q in t:
            if q is not None: r=q if r is None else r+q
        return r
    def mul(a,b): return None if a is None or b is None else a*b
    neg=lambda q:None if q is None else -q
    dg=lambda c,i,j: D1(G[nm[i][j]],c) if nm[i][j] else None
    H=Q(1,2); R3=range(3)
    lo=[[[None]*3 for _ in R3] for _ in R3]; up=[[[None]*3 for _ in R3] for _ in R3]
    for a in R3:
        for b in R3:
            for c in range(b,3):
                q=acc(dg(b,a,c),dg(c,a,b),neg(dg(a,b,c))); lo[a][b][c]=lo[a][c][b]=None if q is None else q*H
    for a in R3:
        for b in R3:
            for c in range(b,3): up[a][b][c]=up[a][c][b]=acc(*[mul(gi[a][e],lo[e][b][c]) for e in R3])
    ddg=lambda a,b,i,j: D2(G[nm[i][j]],a,b) if nm[i][j] else None
    def riem(a,b,c,d):
        q=acc(ddg(b,c,a,d),ddg(a,d,b,c),neg(ddg(a,c,b,d)),neg(ddg(b,d,a,c))); q=None if q is None else q*H
        return acc(q,*[mul(up[e][b][c],lo[e][a][d]) for e in R3],*[neg(mul(up[e][b][d],lo[e][a][c])) for e in R3])
    pairs=[(0,0),(0,1),(1,1),(2,2)]; Ric={}
    for b,d in pairs: Ric[b,d]=acc(*[mul(gi[a][c],riem(a,b,c,d)) for a in R3 for c in R3 if gi[a][c] is not None])
    Ni=N[0].inv(); HN={}
    for i,j in pairs: HN[i,j]=acc(D2(N,i,j),*[neg(mul(up[e][i][j],D1(N,e))) for e in range(2)])*Ni
    tr=lambda M:gi[0][0]*M[0,0]+gi[0][1]*M[0,1]*2+gi[1][1]*M[1,1]+gi[2][2]*M[2,2]
    root=arr([Q(1)]*NN)                                     # sqrt(gamma)=1 on the throat at y=1 in these coordinates
    vol=(det2*g(2,2)).sqrt(root)*N[0]
    Es=[A[1]*Ni,A[2]*Ni]; Eu=[gi[i][0]*Es[0]+gi[i][1]*Es[1] for i in range(2)]; E2=Eu[0]*Es[0]+Eu[1]*Es[1]
    return dict(gi=gi,g=g,Ric=Ric,HN=HN,tr=tr,vol=vol,Eu=Eu,E2=E2,pairs=pairs)
def lagr0(o): return o['vol']*(o['tr'](o['Ric'])+o['E2']*2)     # the dropped term -2 D^2 N is a total derivative
def invariants(o):
    H=Q(1,2); T={p:(o['Ric'][p]+o['HN'][p])*H for p in o['pairs']}; t=o['tr'](T)*Q(-1,3)
    C={p:T[p]+o['g'](*p)*t for p in o['pairs']}; gi=o['gi']; c=lambda i,j:C[min(i,j),max(i,j)]
    m=[[gi[i][0]*c(0,j)+gi[i][1]*c(1,j) for j in range(2)] for i in range(2)]; m3=gi[2][2]*C[2,2]
    CC=m[0][0]*m[0][0]+m[0][1]*m[1][0]*2+m[1][1]*m[1][1]+m3*m3
    v=[c(i,0)*o['Eu'][0]+c(i,1)*o['Eu'][1] for i in range(2)]; ECCE=gi[0][0]*v[0]*v[0]+gi[0][1]*v[0]*v[1]*2+gi[1][1]*v[1]*v[1]
    return CC*4,ECCE*(-4),-o['E2']                           # tr W+W+, F+W+W+F+, S
def power(S,n):
    r=Num.zero()+1
    for _ in range(n): r=r*S
    return r
def member(n):
    """(1/2) f' trWW + f'' FWWF - 2 f Sbar with f=S^n.  n=2 is -2K, n=1 is Gauss-Bonnet on shell."""
    def op(o,I=None):
        WW,FWWF,S=I or invariants(o); q=WW*power(S,n-1)*Q(n,2)-power(S,n+1)*2
        return o['vol']*(q+FWWF*power(S,n-2)*Q(n*(n-1)) if n>1 else q)
    return op
def X2(o): return o['vol']*(o['E2']*o['E2']*4)              # (F^2)^2
def RFF(o):                                                 # Riem_abcd F^ab F^cd
    v,h=o['Eu'],o['HN']; return o['vol']*((v[0]*v[0]*h[0,0]+v[0]*v[1]*h[0,1]*2+v[1]*v[1]*h[1,1])*4)
def K(o): WW,FWWF,S=invariants(o); return o['vol']*(power(S,3)-S*WW*Q(1,2)-FWWF)
def K_wrong(o): WW,FWWF,S=invariants(o); return o['vol']*(power(S,3)*Q(101,100)-S*WW*Q(1,2)-FWWF)
def redefinition(o): R4=o['tr'](o['Ric'])-o['tr'](o['HN'])*2; return o['vol']*(R4*o['E2']*o['E2'])
class Problem:
    def __init__(s,w=1): s.w=w; s.sh={l:shapes(l) for l in (0,2,3,4)}; s.m={}   # w: power of y at which the tide starts
    def eqs(s,sol,order,tests,op=None):
        """field equations at the given (u,eps,lam) order against every test function of the given multipoles"""
        p,q,n=order; g=p*s.w+n; T=[(l,i) for l in tests for i in range(len(s.sh[l]))]
        def fill(K):
            Num.setup(K,len(T)); F=Fields(); background(F)
            for (pp,qq,nn),U in sol.items():
                if pp<=K[0] and qq<=K[1] and nn<=K[2]:
                    for l,v in U.items():
                        for c,b in zip(v,s.sh[l]):
                            if c:
                                for nm,pw,Th in b: F.add(nm,pw+pp*s.w+nn,Th,c,(pp,qq,nn))
            for i,(l,j) in enumerate(T):
                for nm,pw,Th in s.sh[l][j]: F.add(nm,pw-1-g,Th,Q(1),(0,0,0),i)
            return geometry(F)
        def take(L,key): return [sum(w*v for w,v in zip(WT,t[Num.ix[key]])) if t[Num.ix[key]] is not None else Q(0) for t in L.t]
        r=take(lagr0(fill((p,q,n))),(p,q,n))
        if q and op: r=[a+b for a,b in zip(r,take(op(fill((p,0,n))),(p,0,n)))]
        out={}; i=0
        for l in tests: k=len(s.sh[l]); out[l]=r[i:i+k]; i+=k
        return out
    def lin(s,l,g):
        """linearised Einstein-Maxwell operator on the throat for multipole l, field power g, test power -1-g"""
        if (l,g) not in s.m:
            k=len(s.sh[l]); cols=[]
            for j in range(k):
                Num.setup((1,0,0),k); F=Fields(); background(F)
                for nm,pw,Th in s.sh[l][j]: F.add(nm,pw+g,Th,Q(1),(1,0,0))
                for i in range(k):
                    for nm,pw,Th in s.sh[l][i]: F.add(nm,pw-1-g,Th,Q(1),(0,0,0),i)
                L=lagr0(geometry(F)); cols.append([sum(w*v for w,v in zip(WT,t[1])) if t[1] is not None else Q(0) for t in L.t])
            s.m[l,g]=[list(r) for r in zip(*cols)]
        return s.m[l,g]
    def step(s,sol,order,ls,op=None):
        """solve one order; returns the multipoles where no power-series solution exists"""
        r=s.eqs(sol,order,ls,op); bad=[]; U={}
        for l in ls:
            x,_,ok=solve(s.lin(l,order[0]*s.w+order[2]),[-v for v in r[l]]); U[l]=x
            if not ok: bad.append((l,[-v for v in r[l]]))
        sol[order]=U; return bad
def dF2(v,g): return 2*(g+1)*v[1]-2*v[0]-v[2]                # relative change of F^2 at power g on the throat (gauge invariant)
def tide(P):
    """Einstein-Maxwell theory: the l=2 tide to second order. Normalised so that F^2 = F0^2 (1 + u y P_2 + ...)."""
    null=solve(P.lin(2,1),[0]*6)[1]; v=next(w for w in null if dF2(w,1)!=0); v=[c/dF2(v,1) for c in v]; sol={(1,0,0):{2:v}}
    bad=[P.step(sol,o,ls) for o,ls in (((1,0,1),(2,)),((2,0,0),(0,2,4)),((2,0,1),(0,2,4)))]
    return sol,not any(bad),len(null)
def third_order(P,base):
    """Einstein-Maxwell theory at order u^3, multipole 2, power 3: no logarithm (used in Lemma 3)"""
    return not P.step(dict(base),(3,0,0),(2,))
def log_coefficient(P,base,op,extra=None):
    """None, 'first order' if a logarithm is already needed at order u, or the coefficient c in F^2/F0^2 = ... + c u^2 eps y^3 log(y) P_2"""
    sol=dict(base)
    for o,ls in (((0,1,0),(0,)),((0,1,1),(0,)),((1,1,0),(2,)),((1,1,1),(2,))):
        if P.step(sol,o,ls,op): return 'obstructed at order '+str(o)
        if extra and o==(1,1,0): sol[o]={2:[a+extra*b for a,b in zip(sol[o][2],base[1,0,0][2])]}   # add a free tide: must not matter
    if P.step(sol,(2,1,0),(2,),op): return 'obstructed at order (2,1,0)'
    b=P.step(sol,(2,1,1),(2,),op)
    if not b: return Q(0)
    return log_size(P,2,3,b[0][1])
def log_size(P,l,g,rhs):
    """y^g (v log y + w):  M(g) v = 0,  M'(g) v + M(g) w = rhs.  M is quadratic in g, so a central difference is exact. Returns dF2(v)."""
    M=P.lin(l,g); h=Q(1,2); D=[[(a-b)/(2*h) for a,b in zip(r,t)] for r,t in zip(P.lin(l,g+h),P.lin(l,g-h))]
    A=[list(r)+[Q(0)]*6 for r in M]+[list(d)+list(r) for d,r in zip(D,M)]; x,null,ok=solve(A,[0]*6+rhs)
    assert ok and all(dF2(v[:6],g)==0 for v in null)          # solvable, and the answer is unambiguous
    return dF2(x[:6],g)
def linear_log(l,op):
    """first order in the tide: kappa in  F^2 = F0^2 (1 + u y^(l-1) P_l (1 + kappa eps y^2 log y))"""
    P=Problem(l-1); v=next(w for w in solve(P.lin(l,l-1),[0]*6)[1] if dF2(w,l-1)!=0); sol={(1,0,0):{l:[c/dF2(v,l-1) for c in v]}}
    for o in ((1,0,1),(1,0,2)): assert not P.step(sol,o,(l,))
    for o in ((0,1,0),(0,1,1),(0,1,2)): assert not P.step(sol,o,(0,),op)
    for o in ((1,1,0),(1,1,1)): assert not P.step(sol,o,(l,),op)
    b=P.step(sol,(1,1,2),(l,),op); return log_size(P,l,l+1,b[0][1]) if b else Q(0)
def family_formula(n): return Q((-1)**n*6*n*(n-1)*(4*n-3)*(6*n-5),35)
def calibrate():
    """the four numbers printed in arXiv 2612.01349v2, supplement, 'Keeping the exponents and changing the logarithms'"""
    return [linear_log(2,X2),linear_log(2,RFF),linear_log(3,X2),linear_log(3,RFF)]==[Q(-24*20,35),Q(-24*31,35),Q(-10*44,21),Q(-10*67,21)]
def decisive():
    """the checks verify.py runs: name -> True/False"""
    P=Problem(); base,ok,_=tide(P); c=lambda op,x=None:log_coefficient(P,base,op,x)
    return {'Einstein-Maxwell theory needs no logarithm at third order either':third_order(P,base),
     'published linear logarithms of arXiv 2612.01349 reproduced (l=2,3)':calibrate(),
     'second order: Einstein-Maxwell, a field redefinition and Gauss-Bonnet need no logarithm':ok and c(redefinition)==0 and c(member(1))==0,
     'second order: K needs y^3 log y with coefficient exactly -6, with or without an extra free tide':c(K)==-6 and c(K,Q(3,7))==-6,
     'second order: changing one coefficient of K by 1% already fails at first order':c(K_wrong)=='obstructed at order (1, 1, 0)',
     'second order: family member n gives (-1)^n (6/35) n(n-1)(4n-3)(6n-5), n=2..7':all(c(member(n))==family_formula(n) for n in range(2,8))}
if __name__=='__main__':
    P=Problem(); base,ok,k=tide(P); print('Einstein-Maxwell tide: no logarithm at order u or u^2:',ok)
    print('linear tides, kappa_2 and kappa_3 for (F^2)^2 and Riem.F.F:',*[linear_log(l,o) for l in (2,3) for o in (X2,RFF)])
    for nm,op in [('field redefinition R (F^2)^2',redefinition),('Gauss-Bonnet on shell (n=1)',member(1)),('K',K),('K, S^2 Sbar coefficient 1.01',K_wrong)]+[('family member n=%d'%n,member(n)) for n in range(2,8)]:
        print('%-30s'%nm,log_coefficient(P,base,op),flush=True)
    d=decisive(); print(*[('PASS ' if v else 'FAIL ')+k for k,v in d.items()],sep='\n'); sys.exit(not all(d.values()))
