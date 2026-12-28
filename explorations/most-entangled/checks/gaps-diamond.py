"""Exact second-order geometry of the diamond fixed by its two tips p=(-1,0), q=(1,0) for a vacuum wave (G=R=1).
Metric eta + e h + e^2 j.  h is an exact polynomial solution in the gauge h_0a=0, traceless, divergence-free, one l, m=0.
j is needed only through its spherical average: j_tt=-2Phi, j_rr=2M (areal gauge), solved from the averaged second-order
vacuum equations.  Light cones of p and q are solved to second order, so tips, edge and slice are all geometric.
Everything is exact rational arithmetic; the c_k are the amplitudes of the radial profiles."""
import sympy as sp, functools
from sympy.polys.rings import ring
from sympy import QQ, Rational as F
NC=3
RG=ring(['t','x','y','z','r']+['c%d'%i for i in range(NC)]+['s'],QQ); P=RG[0]; t,x,y,z,r=RG[1:6]; C=RG[6:6+NC]; SG=RG[6+NC]
X=(x,y,z); IT,IX,IR=0,(1,2,3),4
d=lambda f,v: f.diff(v)
r2=x**2+y**2+z**2
def leg(l):  # solid harmonic r^l P_l(z/r) in x,y,z
    a,b=sp.symbols('a b'); e=sp.Poly(sp.expand(sp.legendre(l,a)),a); s=P(0)
    for (k,),co in e.terms(): s+=P(QQ(co.p,co.q))*z**k*r2**((l-k)//2)
    return s
def lap(f): return sum((d(d(f,v),v) for v in X),P(0))
def basis(l,par):
    """list over k of TT tensors (3x3 of polys) homogeneous, radial field ~ r^(l+1+2k)"""
    H=leg(l); g=[d(H,v) for v in X]; out=[]
    if par=='odd': L=[y*g[2]-z*g[1], z*g[0]-x*g[2], x*g[1]-y*g[0]]
    for k in range(NC):
        T=[]
        S=lambda a,b:[[(a[i]*b[j]+a[j]*b[i]) for j in range(3)] for i in range(3)]
        G=lambda v:[[d(v[j],X[i])+d(v[i],X[j]) for j in range(3)] for i in range(3)]
        m=lambda q,M:[[q*M[i][j] for j in range(3)] for i in range(3)]
        if par=='odd':
            T.append(m(r2**k,G(L)));  
            if k>=1: T.append(m(r2**(k-1),S(X,L)))
        else:
            T.append(m(r2**k,G(g)))
            if k>=1:
                T.append(m(r2**(k-1),S(X,g))); T.append([[r2**(k-1)*H*(1 if i==j else 0) for j in range(3)] for i in range(3)])
            if k>=2: T.append(m(r2**(k-2)*H,S(X,X)))
        eq=[]
        for M in T:
            v=[sum((M[i][i] for i in range(3)),P(0))]+[sum((d(M[i][j],X[i]) for i in range(3)),P(0)) for j in range(3)]
            eq.append(v)
        rows={}
        for n,v in enumerate(eq):
            for a,f in enumerate(v):
                for mo,co in f.terms(): rows.setdefault((a,mo),[0]*len(T))[n]=sp.Rational(co.numerator,co.denominator)
        if rows: ns=sp.Matrix(list(rows.values())).nullspace(); assert len(ns)==1; w=list(ns[0])
        else: w=[1]
        out.append([[sum((P(QQ(int(w[n].p) if hasattr(w[n],'p') else w[n],int(w[n].q) if hasattr(w[n],'q') else 1))*T[n][i][j] for n in range(len(T))),P(0)) for j in range(3)] for i in range(3)])
    return out
def evolve(M,kind):   # kind 'h': metric data at t=0; 'k': momentum data
    n=0 if kind=='h' else 1; f=1; out=[[P(0)]*3 for _ in range(3)]
    for q in range(2,n+1): f*=q
    while any(M[i][j]!=0 for i in range(3) for j in range(3)):
        out=[[out[i][j]+M[i][j]*t**n/f for j in range(3)] for i in range(3)]
        M=[[lap(M[i][j]) for j in range(3)] for i in range(3)]; f*=(n+1)*(n+2); n+=2
    return out
def dfac(n): 
    v=1
    while n>1: v*=n; n-=2
    return v
def avg(f):  # average over sphere -> poly in t,r,c
    o=P(0)
    for mo,co in f.terms():
        a,b,c=mo[1:4]
        if a%2 or b%2 or c%2: continue
        w=QQ(dfac(a-1)*dfac(b-1)*dfac(c-1),dfac(a+b+c+1)); m=(mo[0],0,0,0,mo[4]+a+b+c)+mo[5:]
        o+=P({m:co*w})
    return o
def divr(f,n):
    return P({mo[:4]+(mo[4]-n,)+mo[5:]:co for mo,co in f.terms()}) if f!=0 else f
def integ(f,i):
    o={}
    for mo,co in f.terms():
        m=list(mo); m[i]+=1; o[tuple(m)]=co/m[i]
    return P(o)
def sub(f,i,g): return f.compose(P.gens[i],g)
def at(f,**k):
    for n,v in k.items(): f=sub(f,{'t':0,'r':4}[n],v if hasattr(v,'ring') else P(v))
    return f
def source(h):
    """averages of second-order Ricci tensor of eta+e h (h_0a=0, TT, wave eq.): tt, t r, r r and spatial trace"""
    xs=(t,)+X; et=(-1,1,1,1); full=[[P(0)]*4 for _ in range(4)]
    for i in range(3):
        for j in range(3): full[i+1][j+1]=h[i][j]
    D=[[[d(full[a][b],xs[c]) for c in range(4)] for b in range(4)] for a in range(4)]
    S=range(1,4)
    def R2(a,b):
        s=P(0)
        for c in S:
            for e in S:
                s+=D[c][e][a]*D[c][e][b]/2 + full[c][e]*(d(D[c][e][a],xs[b])+d(D[a][b][c],xs[e])-d(D[b][e][c],xs[a])-d(D[a][e][c],xs[b]))
        for c in S:
            for e in range(4): s+=et[e]*D[b][c][e]*(D[c][a][e]-D[e][a][c])
        return s/2
    tt=avg(R2(0,0)); tr=P(0); rr=P(0); tc=P(0)
    for i in S:
        tr+=R2(0,i)*X[i-1]
        for j in S:
            q=R2(i,j); rr+=q*X[i-1]*X[j-1]; tc+=q if i==j else 0
    return tt,divr(avg(tr),1),divr(avg(rr),2),avg(tc)
def solve_j(h,extra=None):
    Rtt,Rtr,Rrr,Rtc=source(h)
    # contraction g^ab R_ab at 2nd order also has -h^ab R1_ab = 0 (R1=0). Einstein tensor of order 2 from h:
    sc=-Rtt+Rtc; Gtt=Rtt+sc/2; Gtr=Rtr; Grr=Rrr-sc/2
    # need G1[j] = -G2: G1_tt=2(rM)'/r^2 ; G1_tr=2 dM/dt / r ; G1_rr=2Phi'/r-2M/r^2
    rM=integ(-Gtt*r**2/2,4); M=divr(rM,1)
    assert d(M,t)*2+Gtr*r==0, 'momentum constraint'
    Phi=integ(divr(-Grr*r**2+2*M,1)/2,4)
    return Phi,M
def comps(h):
    """radial functions: h_rr=H P_l, h_r8=J dP, h_88=-H P/2+G W, h_pp=-H P/2-G W; odd: h_rp=a dP, h_8p=b S2"""
    s,c=F(3,5),F(4,5); n=(s,0,c); e=(c,0,-s); f=(0,1,0)
    q=lambda v:P(QQ(v.p,v.q)) if hasattr(v,'p') else P(v)
    ev=lambda g: g.compose([(x,q(s)*r),(y,P(0)),(z,q(c)*r)])
    hh=[[ev(h[i][j]) for j in range(3)] for i in range(3)]
    co=lambda u,v: sum((hh[i][j]*q(sp.Rational(u[i]*v[j])) for i in range(3) for j in range(3)),P(0))
    return dict(rr=co(n,n),r8=co(n,e),ee=co(e,e),pp=co(f,f),rp=co(n,f),ep=co(e,f))

th=sp.symbols('th'); xx=sp.symbols('xx')
def ang(l):
    c=xx; Pl=sp.legendre(l,c); D=sp.diff(Pl,c); lam=l*(l+1); s2=1-c**2
    W=-sp.Rational(lam,2)*Pl+c*D
    av=lambda f: sp.integrate(sp.expand(f),(c,-1,1))/2
    return dict(P=Pl,D=D,W=W,PP=av(Pl**2),VV=av(s2*D**2),WW=av(W**2),PPt=None)
def q(v): v=sp.Rational(v); return P(QQ(int(v.p),int(v.q)))
def run(l,par,kind):
    B=basis(l,par); h=[[sum((C[k]*B[k][i][j] for k in range(NC)),P(0)) for j in range(3)] for i in range(3)]
    h=evolve(h,kind)
    assert avg(sum((h[i][i] for i in range(3)),P(0)))==0
    Phi,M=solve_j(h); co=comps(h); A=ang(l); a0=dict(xx=0)
    s0,c0=F(3,5),F(4,5); Pl=A['P'].subs(xx,c0); V=-s0*A['D'].subs(xx,c0); W=A['W'].subs(xx,c0)
    PP,VV,WW=q(A['PP']),q(A['VV']),q(A['WW'])
    hsq=avg(sum((h[i][j]**2 for i in range(3) for j in range(3)),P(0)))
    if par=='even':
        H=co['rr']/P(q(Pl)) if False else co['rr']*q(1/Pl); J=co['r8']*q(1/V); G=(co['ee']-co['pp'])*q(1/(2*W))
        assert co['ee']+co['pp']+co['rr']==0
        hhrr=H**2*PP+J**2*VV; trH2=H**2*PP/2+2*G**2*WW
        assert hsq==H**2*PP+2*J**2*VV+trH2
    else:
        H=J=P(0); aa=co['rp']*q(1/V); hhrr=aa**2*VV; trH2=hsq-2*hhrr
    one=P(1)
    cone=lambda f: at(f,t=one-r)
    Ur=cone(H)*QQ(-1,2); U=integ(Ur,4)
    U2r=(Ur**2*PP+divr(U**2,2)*VV + 2*(cone(H)*Ur*PP+divr(cone(J)*U,1)*VV)+cone(hhrr)+2*cone(Phi)-2*cone(M)-U*cone(d(H,t))*PP)/2
    U2=integ(U2r,4); e=lambda f: at(f,t=P(0),r=one)
    u=e(U); 
    if kind=='h': r1=u; t1=P(0); r_2=e(U2)+u*e(Ur)*PP
    else: r1=P(0); t1=u; r_2=e(U2)
    A2=r1**2*PP+2*r_2 - r1*e(H)*PP + (r1**2-t1**2)*VV/2 + r1*e(J)*VV - (t1*e(d(H,t))+r1*e(d(H,r)))*PP/2 + e(H)**2*PP/8 - e(trH2)/4
    # 4-volume: integrate over t from -(1-r) to 1-r
    dens=(Phi+M-hsq/4)*r**2; It=integ(dens,0); I=at(It,t=one-r)-at(It,t=r-one)
    V4=at(integ(I,4),r=one)+at(integ(2*r**2*U2,4),r=one)+(u**2*PP if kind=='h' else 0)
    j0=at((M-(hsq/4))*r**2,t=P(0)); V3=at(integ(j0,4),r=one)+r_2+(r1**2*PP if kind=='h' else -l*u**2*PP/2)
    # graviton modular K. Radial field: odd: h_rp = Ph/r^2 dP ; even: h_rr=Ph/r^3 P_l
    Ph=(aa*r**2 if par=='odd' else H*r**3); lam=l*(l+1); mu=lam-2
    DD=lambda f: -d(d(f,r),r)+divr(f,2)*lam
    N=QQ(2*lam,mu) if par=='odd' else QQ(2,lam*mu)
    f0=lambda g: at(g,t=P(0)); PK=f0(d(Ph,t))*QQ(-1,2); P0=f0(Ph)
    quad=lambda f: d(f,r)**2+lam*divr(f**2,2)
    if par=='odd': dn=quad(PK)+(DD(P0)/2)**2; X=PK**2
    else: dn=DD(PK)**2+quad(DD(P0)/2); X=d(PK,r)**2+lam*divr(PK**2,2)
    # K=(1/8G) N 4pi<P^2> int beta dn ; everything below in units 4pi, so K=(1/8) N PP int
    Kq=at(integ(dn*(1-r**2)/2,4),r=one)*N*PP/8
    out=dict(A=A2,V3=V3,V4=V4,T=P(0),K=Kq,u=u)
    out['Q3']=-(A2-2*V3)/4; out['Q4']=-(A2-3*V4)/4; out['QT']=-A2/4; out['aux']=(H,J,Phi,M,PK,P0,PP,N,X)
    # edge moved to the place where A-(2/R)V3 is stationary: gains (1/2)(l-1)(l+2)... computed by hand in the text
    return out

def setup(l,par,kind):
    B=basis(l,par); h=[[sum((C[k]*B[k][i][j] for k in range(NC)),P(0)) for j in range(3)] for i in range(3)]
    h=evolve(h,kind); Phi,M=solve_j(h); co=comps(h); A=ang(l); s0,c0=F(3,5),F(4,5)
    Pl=A['P'].subs(xx,c0); V=-s0*A['D'].subs(xx,c0); W=A['W'].subs(xx,c0)
    hsq=avg(sum((h[i][j]**2 for i in range(3) for j in range(3)),P(0)))
    PP,VV,WW=q(A['PP']),q(A['VV']),q(A['WW'])
    H=co['rr']*q(1/Pl); J=co['r8']*q(1/V); G=(co['ee']-co['pp'])*q(1/(2*W))
    return H,J,G,Phi,M,hsq,PP,VV,WW
def go(l,kind):
    H,J,G,Phi,M,hsq,PP,VV,WW=setup(l,'even',kind); one=P(1); cone=lambda f: at(f,t=one-r); e=lambda f: at(f,t=P(0),r=one)
    hhrr=H**2*PP+J**2*VV; trH2=H**2*PP/2+2*G**2*WW
    Ur=cone(H)*QQ(-1,2); U0=integ(Ur,4); tip=e(U0); U=U0-tip+SG
    U2r_r2=(r**2*Ur**2*PP+U**2*VV+2*r**2*cone(H)*Ur*PP+2*r*cone(J)*U*VV+r**2*(cone(hhrr)+2*cone(Phi)-2*cone(M)-U*cone(d(H,t))*PP))/2
    r1,t1=(SG,P(0)) if kind=='h' else (P(0),SG)
    U2e=-r1*e(Ur)*PP
    A2=r1**2*PP-r1*e(H)*PP+(r1**2-t1**2)*VV/2+r1*e(J)*VV-(t1*e(d(H,t))+r1*e(d(H,r)))*PP/2+e(H)**2*PP/8-e(trH2)/4
    It=integ((Phi+M-hsq/4)*r**2,0); I=at(It,t=one-r)-at(It,t=r-one)
    V4=at(integ(I,4),r=one)+QQ(2,3)*U2e-QQ(2,3)*at(integ(r*U2r_r2,4),r=one)+r1**2*PP
    V3=at(integ(at((M-hsq/4)*r**2,t=P(0)),4),r=one)+r1**2*PP-l*t1**2*PP/2
    out={}
    for n,X in (('V4',A2-3*V4),('V3',A2-2*V3)):
        a=X.coeff(SG**2) if X!=0 else 0; b=X.diff(SG).compose(SG,P(0))
        st=(None if a==0 else X-X+X.compose(SG,-b/(2*a)))
        out[n]=dict(hess=a,lin=b,attip=-X.compose(SG,tip)/4,stat=None if st is None else -st/4)
    out['tip']=tip; out['PP']=PP
    return out

if __name__=='__main__':
    # usage: python gaps-diamond.py 2 8      (l from 2 to 8, about 15 s)
    import sys
    a,b=(int(x) for x in (sys.argv[1:3] if len(sys.argv)>2 else (2,4)))
    for l in range(a,b+1):
        lam=l*(l+1)
        for kind,nm in (('h','metric'),('k','momentum')):
            o=run(l,'odd',kind); print('l',l,'odd ',nm,': Q-K at fixed V4 =',o['Q4']-o['K'],' | at fixed V3 =',o['Q3']-o['K'])
        for kind,nm in (('h','metric'),('k','momentum')):
            o=go(l,kind); K=run(l,'even',kind)['K']; w,v=o['V4'],o['V3']
            print('l',l,'even',nm,': edge from tips: V4',w['attip']-K,'| V3',v['attip']-K)
            print('          stationary edge: V4',(w['stat']-K if w['stat'] is not None else 'no dependence on the edge: Hessian %s, linear %s'%(w['hess'],w['lin'])),'| V3',v['stat']-K)
