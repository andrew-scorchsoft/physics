"""Exact obstruction residues for tides on extremal RN (r_h=1, L = R - F^2), arithmetic mod p. Build: see build()."""
import ctypes, os, subprocess, tempfile, sys
import numpy as np
from fractions import Fraction
HERE=os.path.dirname(os.path.abspath(__file__)); NOPS=48
OPS=dict(WFF=15,FF_FF=16,FF_FbFb=17,WWW=18,WW_FF=19,FWWF=20,WW_FbFb=21,WFF_FF=22,WFF_FbFb=23,FF3=24,FF2_FbFb=25,dFF2=26,dFF_dFbFb=27,FbFdFdF=28,
         R2=29,Ric2=30,Riem2=31,RFF=32,RicFF=33,RiemFF=34,F2sq=35,F4=36,
         PW2=37,WWbar=38,SSWW=39,SFWWF=40,WFFsq=41,S3Sb=42,SFbdF=43,SSWWb=44,WWWS=45,PF2=46,TOWER=47)
PRIMES=[2147483629,2147483549,2147483477,2147483269,2147483249,2147483237,2147483053,2147482949,2147482937,2147482817]
_lib=None
def build():
    global _lib
    if _lib is None:
        so=os.path.join(tempfile.mkdtemp(),'engine.so')
        subprocess.check_call(['g++','-O3','-march=native','-shared','-fPIC','-o',so,os.path.join(HERE,'engine.cpp')])
        _lib=ctypes.CDLL(so)
    return _lib
def sqrtm1(p):
    for a in range(2,50):
        r=pow(a,(p-1)//4,p)
        if r*r%p==p-1: return r
def call(p,L,K,es,et,g,gv,A,Av,mode,im):
    lib=build(); out=np.zeros((NOPS,8,L),dtype=np.uint64); ov=np.zeros(NOPS,dtype=np.int32)
    g=np.ascontiguousarray(g,dtype=np.uint64);A=np.ascontiguousarray(A,dtype=np.uint64);gv=np.array(gv,dtype=np.int32);Av=np.array(Av,dtype=np.int32)
    P=lambda a:a.ctypes.data_as(ctypes.c_void_p)
    lib.run(ctypes.c_uint64(p),L,K,ctypes.c_int64(es),ctypes.c_int64(et),ctypes.c_uint64(im),P(g),P(gv),P(A),P(Av),mode,P(out),P(ov))
    return out,ov
def ser(L,m,p):  # (1+y)^m
    c=[1]
    for n in range(1,L): c.append(c[-1]*(m-n+1)%p*pow(n,-1,p)%p)
    return c
def cv(a,b,L,p): return [sum(a[i]*b[n-i] for i in range(n+1))%p for n in range(L)]
def legendre(l):
    a,b=[Fraction(1)],[Fraction(0),Fraction(1)]
    if l==0:return a
    for n in range(1,l):
        c=[Fraction(0)]*(n+2)
        for i,x in enumerate(b): c[i+1]+=x*(2*n+1)/(n+1)
        for i,x in enumerate(a): c[i]-=x*n/(n+1)
        a,b=b,c
    return b
def pmul(a,b):
    r=[Fraction(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): r[i+j]+=x*y
    return r
def jet(poly,c0,K,p):
    q=[x.numerator%p*pow(x.denominator,-1,p)%p for x in poly]; out=[]
    from math import comb
    for k in range(K): out.append(sum(comb(i,k)*q[i]*pow(c0,i-k,p) for i in range(k,len(q)))%p)
    return out
def jinv(a,K,p):
    r=[pow(a[0],-1,p)]
    for n in range(1,K): r.append(-r[0]*sum(a[i]*r[n-i] for i in range(1,n+1))%p)
    return r
class Fields:
    """Accumulates background + masks; every mode is dict(l,par,f={H0,H2,K,a} or {h,b}) of L-lists."""
    def __init__(s,p,L,c0,K=3):
        s.p,s.L,s.K,s.c0=p,L,K,c0
        s.g=np.zeros((16,8,L,K),dtype=object);s.A=np.zeros((4,8,L,K),dtype=object)
        s.gv=[999]*16;s.Av=[999]*4
        s.one=[1]+[0]*(K-1); s.sin2=jet([Fraction(1),Fraction(0),Fraction(-1)],c0,K,p); s.isin2=jinv(s.sin2,K,p)
        x=lambda m:ser(L,m,p)
        s.b={0:(2,[-v for v in x(-2)],s.one),5:(-2,x(2),s.one),10:(0,x(2),s.isin2),15:(0,x(2),s.sin2)}
        for i,(v,r,j) in s.b.items(): s.gv[i]=v; s.put(s.g,i,0,r,j)
        s.Av[0]=1; s.put(s.A,0,0,x(-1),s.one)  # A_t = y/x
    def put(s,arr,i,m,r,j):
        for n in range(s.L):
            for k in range(s.K): arr[i,m,n,k]=(arr[i,m,n,k]+r[n]*j[k])%s.p
    def pjet(s,l,ini,n):
        """Taylor jet of a solution of (1-c^2)P''-2cP'+l(l+1)P=0 at c0 with P,P'=ini. Works for any l in F_p."""
        p,c=s.p,s.c0; a=[ini[0]%p,ini[1]%p]; lam=l*(l+1)%p; iv=pow(1-c*c,-1,p)
        for k in range(n-2): a.append((2*c*(k+1)*(k+1)*a[k+1]+(k*(k-1)+2*k-lam)*a[k])*iv*pow((k+1)*(k+2),-1,p)%p)
        return a
    def mode(s,m,l,f,ini=None):
        p,L,K=s.p,s.L,s.K
        if l==0: ini=(1,0)
        if ini is None: P=legendre(l); ini=(jet(P,s.c0,2,p))
        Pf=s.pjet(l,ini,K+1); Pj=Pf[:K]
        jm=lambda a,b:cv(a,b,K,p)
        for key,i in (('H0',0),('H2',5),('K',10),('K',15)):
            if key in f: v,r,j=s.b[i]; s.put(s.g,i,m,cv(r,f[key],L,p),jm(j,Pj))
        if 'a' in f: s.put(s.A,0,m,f['a'],Pj)
        if 'h' in f or 'b' in f:
            O=jm([(k+1)*Pf[k+1]%p for k in range(K)],s.sin2)
            if 'h' in f:
                for i in (3,12): s.gv[i]=1; s.put(s.g,i,m,f['h'],O)
            if 'b' in f: s.Av[3]=0; s.put(s.A,3,m,f['b'],O)
    def run(s,es,et,mode,im=0): return call(s.p,s.L,s.K,es,et,s.g,s.gv,s.A,s.Av,mode,im)
def rref(M,p,order):
    M=[r[:] for r in M]; piv={}; row=0
    for c in order:
        k=next((i for i in range(row,len(M)) if M[i][c]%p),None)
        if k is None: continue
        M[row],M[k]=M[k],M[row]; iv=pow(M[row][c],-1,p); M[row]=[x*iv%p for x in M[row]]
        for i in range(len(M)):
            if i!=row and M[i][c]: f=M[i][c]; M[i]=[(x-f*y)%p for x,y in zip(M[i],M[row])]
        piv[c]=row; row+=1
    return M,piv
def rank(M,p): return len(rref([[x%p for x in r] for r in M],p,range(len(M[0])))[1]) if M else 0
def gr_mode(p,l,par,e,L,extra=4):
    """Static solution of linearised Einstein-Maxwell theory starting at relative order y^e."""
    N=L+extra; names=['H0','H2','K','a'] if par=='e' else ['h','b']; cols=[]
    for n in range(N):
        for nm in names:
            col=[]
            for c0 in (2,3,5):
                F=Fields(p,N,c0); u=[0]*N;u[n]=1; F.mode(1,l,{nm:u},(3*c0+1,7*c0+2)); o,ov=F.run(e,0,0)
                for q in range(1,15): col+=[(q,c0,int(ov[q])+i,int(o[q,1,i])) for i in range(N)] if ov[q]!=999 else []
            cols.append(col)
    keys=sorted({k[:3] for c in cols for k in c}); lo={}
    for c in cols:
        d={}
        for q,c0,i,v in c: d.setdefault((q,c0),[]).append(i)
        for k,v in d.items(): lo[k]=min(lo.get(k,10**9),max(v))
    keys=[k for k in keys if k[2]<=lo[(k[0],k[1])]]; ds=[{k[:3]:k[3] for k in c} for c in cols]
    M=[[d.get(k,0) for d in ds] for k in keys]; M=[r for r in M if any(r)]
    nc=len(cols); order=list(range(nc-1,-1,-1)); R,piv=rref(M,p,order)
    free=[c for c in range(len(names)) if c not in piv]
    assert len(free)==1,('multiplicity',l,par,e,len(free))
    v=[0]*nc; v[free[0]]=1
    for c,r in piv.items(): v[c]=-R[r][free[0]]%p
    return {nm:[v[n*len(names)+i] for n in range(L)] for i,nm in enumerate(names)}
EXP=dict(Ur=lambda l:l-1,Vr=lambda l:l+1,Us=lambda l:-l,Vs=lambda l:-l-2)
class Calc:
    def __init__(s,p,L=7): s.p,s.L,s.im=p,L,sqrtm1(p); s.modes={}; s.bg()
    def m(s,l,par,k):
        if (l,par,k) not in s.modes: s.modes[l,par,k]=gr_mode(s.p,l,par,EXP[k](l),s.L)
        return s.modes[l,par,k]
    def bg(s):
        """First-order corrected extremal background for every operator, as {H0,H2,a} lists; horizon radius and position fixed."""
        p,L=s.p,s.L; N=L-1; names=['H0','H2','a']; un=[(nm,n) for n in range(N) for nm in names if (nm,n)!=('H0',0)]
        tests=[(nm,n) for n in range(N) for nm in ('H0','H2','K','a')]; rows=[]; src=[]
        for nm,n in tests:
            F=Fields(p,L,2); F.mode(2,0,{nm:[1]+[0]*(L-1)}); o,ov=F.run(0,-1-n,1,s.im); src.append([s.at(o,ov,q,2,n) if q>14 else 0 for q in range(NOPS)])
            r=[]
            for um,un_ in un:
                F=Fields(p,L,2); F.mode(2,0,{nm:[1]+[0]*(L-1)}); u=[0]*L;u[un_]=1; F.mode(1,0,{um:u}); o,ov=F.run(0,-1-n,0); r.append(s.at(o,ov,0,3,n))
            rows.append(r)
        s.g1={}
        for name,q in OPS.items():
            M=[r+[-sr[q]%p] for r,sr in zip(rows,src)]; R,piv=rref(M,p,range(len(un)))
            assert all(R[i][-1]==0 for i in range(len(piv),len(R))),('no extremal background',name)
            f={nm:[0]*L for nm in names}
            for i,(nm,n) in enumerate(un): f[nm][n]=R[piv[i]][-1] if i in piv else 0
            s.g1[q]=f; 
        s.freebg=[un[i] for i in range(len(un)) if i not in piv]
    def at(s,o,ov,q,mask,i):
        if ov[q]==999: return 0
        j=i-int(ov[q]); assert j<s.L,'precision'
        return int(o[q,mask,j]) if j>=0 else 0
    def nodes(s,l,l2,extra=0):
        p=s.p;n=l+l2+8+extra; xs=list(range(2,2+n)); w=[]
        for i,xi in enumerate(xs):
            poly=[1];den=1
            for j,xj in enumerate(xs):
                if i!=j:
                    den=den*(xi-xj)%p; q=[0]*(len(poly)+1)
                    for k,a in enumerate(poly): q[k+1]=(q[k+1]+a)%p; q[k]=(q[k]-a*xj)%p
                    poly=q
            w.append(sum(a*2*pow(k+1,-1,p) for k,a in enumerate(poly) if k%2==0)*pow(den,-1,p)%p)
        return xs,w
    def res(s,l,reg,sing,extra=0,ops=None):
        """Residue for every operator: reg=(par,'Ur'|'Vr'), sing=(par,'Us'|'Vs')."""
        p,L=s.p,s.L; ops=ops or list(OPS); a=s.m(l,*reg);b=s.m(l,*sing);es,et=EXP[reg[1]](l),EXP[sing[1]](l); i0=-1-es-et
        tot={k:0 for k in ops}
        for c0,w in zip(*s.nodes(l,l,extra)):
            F=Fields(p,L,c0);F.mode(1,l,a);F.mode(2,l,b);o,ov=F.run(es,et,1,s.im); F0=(F.g.copy(),F.A.copy())
            for k in ops:
                q=OPS[k]; r=s.at(o,ov,q,3,i0)
                F.g,F.A=F0[0].copy(),F0[1].copy(); F.mode(4,0,s.g1[q]); o2,ov2=F.run(es,et,0); r+=s.at(o2,ov2,0,7,i0)
                tot[k]=(tot[k]+w*r)%p
        return tot
    def ang(s,l,vals):
        """vals[c0]=(A,B1,B2,C): integrand A P^2+(B1+B2)PP'+C P'^2, a rotational scalar. Returns its integral / int P^2 dc.
        Uses int |grad P|^2 = lam int P^2, int |grad grad P|^2 = lam(lam-1) int P^2; three points check the reduction."""
        p=s.p; lam=l*(l+1)%p; rs=set()
        for c,(A,B1,B2,C) in vals.items():
            x3=-(B1+B2)*pow(2*lam*c,-1,p)%p; x2=(C-2*c*c*x3)*pow(1-c*c,-1,p)%p; x1=(A-lam*lam*x3)%p
            rs.add((x1,x2,x3))
        assert len(rs)==1,'not a rotational scalar'
        x1,x2,x3=rs.pop(); return (x1+lam*x2+lam*(lam-1)*x3)%p
    def resf(s,l,reg,sing,ops,pts=(2,3)):
        """Same residues as res(), divided by int P_l^2 dc, for any l in F_p (l formal)."""
        p,L=s.p,s.L; a=s.m(l,*reg);b=s.m(l,*sing);es,et=EXP[reg[1]](l),EXP[sing[1]](l); i0=-1-es-et; V={k:{c:[] for c in pts} for k in ops}
        for c0 in pts:
            for i1 in ((1,0),(0,1)):
                for i2 in ((1,0),(0,1)):
                    F=Fields(p,L,c0);F.mode(1,l,a,i1);F.mode(2,l,b,i2);o,ov=F.run(es,et,1,s.im); F0=(F.g.copy(),F.A.copy())
                    for k in ops:
                        q=OPS[k]; r=s.at(o,ov,q,3,i0); F.g,F.A=F0[0].copy(),F0[1].copy(); F.mode(4,0,s.g1[q]); o2,ov2=F.run(es,et,0); V[k][c0].append((r+s.at(o2,ov2,0,7,i0))%p)
        return {k:s.ang(l,V[k]) for k in ops}
    def normf(s,l,par,ch,pts=(2,3)):
        p=s.p;a=s.m(l,par,ch+'r');b=s.m(l,par,ch+'s');es,et=EXP[ch+'r'](l),EXP[ch+'s'](l);v=[]
        for d in (-1,1):
            V={}
            for c0 in pts:
                V[c0]=[]
                for i1 in ((1,0),(0,1)):
                    for i2 in ((1,0),(0,1)):
                        F=Fields(p,s.L,c0);F.mode(1,l,a,i1);F.mode(2,l,b,i2);o,ov=F.run(es+d,et-d,0);V[c0].append(s.at(o,ov,0,3,-1-es-et))
            v.append(s.ang(l,V))
        return (v[1]-v[0])*pow(2,-1,p)%p
    def norm(s,l,par,ch):
        """W: residue of S0''[log(y) h_reg, h_sing], from the exact quadratic dependence on the exponent.
        The exponents move oppositely, so total derivatives still have no residue."""
        p=s.p;a=s.m(l,par,ch+'r');b=s.m(l,par,ch+'s');es,et=EXP[ch+'r'](l),EXP[ch+'s'](l);v=[]
        for d in (-1,0,1):
            t=0
            for c0,w in zip(*s.nodes(l,l)):
                F=Fields(p,s.L,c0);F.mode(1,l,a);F.mode(2,l,b);o,ov=F.run(es+d,et-d,0);t+=w*s.at(o,ov,0,3,-1-es-et)
            v.append(t%p)
        assert v[1]==0; return (v[2]-v[0])*pow(2,-1,p)%p
def crt(rs,ps):
    x,m=0,1
    for r,p in zip(rs,ps): x+=m*((r-x)*pow(m,-1,p)%p); m*=p
    return x,m
def recon(rs,ps):
    x,m=crt(rs,ps); from math import isqrt
    a,b,u,v=m,x%m,0,1; B=isqrt(m//2)
    while b>B: q=a//b; a,b,u,v=b,a-q*b,v,u-q*v
    return Fraction(b,v) if v else None
def unit(L,n): return [int(i==n) for i in range(L)]
def leading_response(c,l,op,par,f=None):
    """First-order response of the even sector, at the leading power y^(l-1), to the regular tide (par,'Ur').
    Returns (H0-H2, solvable). H0-H2 != 0 at l=2 means tidal curvature ~1/y at the horizon even without a logarithm."""
    p,L=c.p,c.L; e=EXP['Ur'](l); h=c.m(l,par,'Ur'); NM=('H0','H2','K','a'); src=[];rows=[]; ini=((1,0),(0,1)); q=OPS[op]
    for t in NM:
        V=[];
        for i1 in ini:
            for i2 in ini:
                F=Fields(p,L,2);F.mode(1,l,h,i1);F.mode(2,l,{t:unit(L,0)},i2);o,ov=F.run(e,-1-e,1,c.im);r=c.at(o,ov,q,3,0)
                F.mode(4,0,c.g1[q]);o,ov=F.run(e,-1-e,0);V.append((r+c.at(o,ov,0,7,0))%p)
        src.append(c.ang(l,{2:V})); row=[]
        for u in NM:
            V=[]
            for i1 in ini:
                for i2 in ini: F=Fields(p,L,2);F.mode(1,l,{u:unit(L,0)},i1);F.mode(2,l,{t:unit(L,0)},i2);o,ov=F.run(e,-1-e,0);V.append(c.at(o,ov,0,3,0))
            row.append(c.ang(l,{2:V}))
        rows.append(row)
    s=1 if par=='e' else pow(c.im,-1,p)
    M,piv=rref([r+[-x*s%p] for r,x in zip(rows,src)],p,(2,3,0,1)); ok=all(r[-1]==0 for r in M[len(piv):]); free=[u for u in (0,1) if u not in piv]
    v=[M[piv[j]][-1] if j in piv else 0 for j in range(4)]; return (v[0]-v[1])%p,ok,free,v
