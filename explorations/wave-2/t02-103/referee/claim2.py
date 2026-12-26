"""Checks a saved K=6 solution with my own supersymmetry / factorisation tests.
Only the *evaluation* of the candidate function Z(p) uses the author's file; every test below is mine."""
import sys,os
sys.path.insert(0,sys.argv[2])
import certificate as cert, random as _r
from ref6s import *
import ref6s
import ff
assert ff.P==P or cert.P==P,(ff.P,cert.P,P)
rnd=ref6s.rnd
o=cert.Sol(cert.load(sys.argv[1]));K6=o.K;a=o.a
def th(K):return cert.Kin([tuple(x) for x in K.la],[tuple(x) for x in K.lt])
def rot(K,sq):return Kin([K.la[i] for i in sq],[K.lt[i] for i in sq])
def Z(K):return o.n4part(th(K))
Zl=[(1,2),(1,3),(1,4),(2,3),(3,4),(2,4)]
I0=[tuple(i for i in range(6) if L in Zl[i]) for L in(1,2,3,4)]
def cyc_comp(r):
    """component Z_r: legs i -> (i+r); returns index sets and sign of sorted ordering"""
    sg=1;I=[]
    for J in I0:
        m=[(i+r)%6 for i in J];sg*=psign(m);I.append(tuple(sorted(m)))
    return I,sg
def basisV(K):
    B=K.b;p,q=next((p,q) for p,q in itertools.combinations(range(6),2) if B[p][q])
    out=[]
    for c in [t for t in range(6) if t not in(p,q)]:
        v=[0]*6;v[p],v[q],v[c]=B[q][c],B[c][p],B[p][q];out.append(v)
    # pick two independent mod lambda
    from itertools import combinations
    L=[[K.la[i][0] for i in range(6)],[K.la[i][1] for i in range(6)]]
    for x,y in combinations(out,2):
        if leftnull([list(c) for c in L+[x,y]])[1]==4:return x,y
def w(K,I,v):
    i,j,l=I;return (v[i]*K.a[j][l]-v[j]*K.a[i][l]+v[l]*K.a[i][j])%P
def M4(K,comps):
    v1,v2=basisV(K);rows=[]
    for I in comps:
        X=[(w(K,J,v1),w(K,J,v2)) for J in I];pol=[1]
        for x,y in X:
            n=[0]*(len(pol)+1)
            for i,c in enumerate(pol):n[i]=(n[i]+c*x)%P;n[i+1]=(n[i+1]+c*y)%P
            pol=n
        rows.append(pol)
    return rows
comps=[cyc_comp(r) for r in range(6)]
def susy(K):
    N,rk=leftnull(M4(K,[c[0] for c in comps]));T=[comps[r][1]*Z(rot(K,[(i+r)%6 for i in range(6)])) for r in range(6)]
    return rk,all(sum(x*y for x,y in zip(n,T))%P==0 for n in N)
def okpt(K):return all(K.S(*I) for I in((0,1),(1,2),(2,3),(3,4),(4,5),(5,0),(0,1,2),(1,2,3),(2,3,4)))
def kin_ij(i,j,br):
    rest=[t for t in range(6) if t not in(i,j)]
    la=[[R(),R()] for _ in range(6)];lt=[[R(),R()] for _ in range(6)];c=R();lt[j]=[c*v%P for v in lt[i]]
    solve2(la,lt,rest[0],rest[1],tot(la,lt,[i,j]+rest[2:]));K=Kin(la,lt);return K if br==0 else Kin(K.lt,K.la)
rnd.seed(77)
print('label',o.lab,'a=',a,'  s^2u^2(s+u)^2 pattern (0,0,c,2c)?',a[0]==0 and a[1]==0 and (2*a[2]-a[3])%P==0)
# also note: feval uses a_q (s^{K-q}u^q + sym), middle term once
res=[susy(k) for k in (genkin() for _ in range(30)) if okpt(k)];print('N=4 Ward identity, generic:',len(res),set(res))
for (i,j) in((0,3),(1,4),(2,5)):
    for br in(0,1):
        res=[susy(k) for k in (kin_ij(i,j,br) for _ in range(10)) if okpt(k)];print('  legs',(i,j),'branch',br,len(res),set(res))
# rank loss anywhere else?
bad=[]
for i,j in itertools.combinations(range(6),2):
    for br in(0,1):
        ks=kin_ij(i,j,br);rk=leftnull(M4(ks,[c[0] for c in comps]))[1]
        if rk<5:bad.append((i,j,br,rk))
print('rank below 5 at two-leg collinear points:',bad)

def f(s,u):return sum(c*(pow(s,K6-q,P)*pow(u,q,P)+(pow(s,q,P)*pow(u,K6-q,P) if 2*q!=K6 else 0)) for q,c in enumerate(a))%P
def swapK(K):return Kin(K.lt,K.la)
def residue(K,pole,conj=False):
    """residue of Z at a point where the pole variable vanishes: move all square spinors along lt_i + t c_i chi (three legs),
    multiply by the three denominators (each linear in t) and interpolate. conj: K given with angle/square swapped"""
    while True:
        legs=rnd.sample(range(6),3);i,j,l=legs;c=[K.a[j][l],K.a[l][i],K.a[i][j]];chi=[R(),R()]
        def at(t):
            lt=[r[:] for r in K.lt]
            for x,cc in zip(legs,c):lt[x]=[(lt[x][q]+t*cc*chi[q])%P for q in(0,1)]
            return Kin(K.la,lt)
        den=[(2,3),(1,2,3),(2,3,4)]
        if at(1).S(*pole)==0:continue
        pts=[]
        t=0
        while len(pts)<14:
            t+=1;k=at(t)
            if any(k.S(*d)==0 for d in den):continue
            z=Z(swapK(k) if conj else k)
            for d in den:z=z*k.S(*d)%P
            pts.append((t,z))
        # polynomial of degree 7+3=10: use 11 points, check with the rest
        def ev(x):
            r=0
            for a_,(ta,za) in enumerate(pts[:11]):
                n=za;dd=1
                for b_,(tb,_) in enumerate(pts[:11]):
                    if a_!=b_:n=n*(x-tb)%P;dd=dd*(ta-tb)%P
                r=(r+n*inv(dd))%P
            return r
        assert all(ev(tx)==zx for tx,zx in pts[11:])
        v=ev(0)
        for d in den:
            if d!=pole:v=v*inv(K.S(*d))%P
        return v
for st,pole in((1,(1,2,3)),(2,(2,3,4))):
    c=Chan(I0,st);rat_=set()
    for _ in range(8):
        k=polekin(c.L)
        sL,uL=k.S(c.L[0],c.L[1]),k.S(c.L[1],c.L[2]);sR,uR=k.S(c.R[0],c.R[1]),k.S(c.R[1],c.R[2])
        if 0 in(sL,uL,sR,uR,k.S(2,3)):continue
        mine=-c.sg*ev2(c.QL,sL,uL)*ev2(c.QR,sR,uR)%P*(f(sL,uL)*inv(sR*uR)+f(sR,uR)*inv(sL*uL))%P
        rat_.add(residue(k,pole)*inv(mine)%P)
    print('three-particle pole',pole,'their residue / my A4 x A4 :',{r if r<P//2 else r-P for r in rat_})
def B5(la5,lt5,m,conj):
    """N=4 five-point function read from the pole at legs (2,3) of Z1, five-point leg m carrying the exchanged gluon"""
    x,y=R(),R();l1=[R(),R()];l2=[(la5[m][c]-x*l1[c])*inv(y)%P for c in(0,1)]
    o4=[(m+t)%5 for t in range(1,5)]           # legs 4,5,0,1
    la=[None]*6;lt=[None]*6
    la[2],la[3]=l1,l2;lt[2]=[x*v%P for v in lt5[m]];lt[3]=[y*v%P for v in lt5[m]]
    for leg,q in zip((4,5,0,1),o4):la[leg],lt[leg]=la5[q],lt5[q]
    K=Kin(la,lt);v=residue(K,(2,3),conj);fac=x*y%P*K.a[2][3]%P;pos=[2,3,4,5,0,1]
    for J in I0:
        Jx=J if not conj else tuple(t for t in range(6) if t not in J)
        aa=[t for t in Jx if t in(2,3)];jj=sorted([t for t in Jx if t not in(2,3)],key=pos.index)
        fac=fac*K.a[jj[0]][jj[1]]%P*psign(aa+jj)%P
        if conj:fac=fac*psign(list(J)+list(Jx))
    return v*inv(fac)%P
for conj in(False,True):
    ok=True
    for _ in range(4):
        la5=[[R(),R()] for _ in range(5)];lt5=[[R(),R()] for _ in range(5)];solve2(la5,lt5,3,4,tot(la5,lt5,range(3)))
        vals={B5(la5,lt5,m,conj) for m in(0,1,2,3,4) for _ in(0,1)}
        ok&=len(vals)==1
    print('two-particle pole, branch',int(conj),': one five-point function for all splittings and all five rotations:',ok)
# the twelve-supercharge piece
T3,Sm=cert.drop(o.lab);S=tuple(i-1 for i in Sm)
from n4 import order_sign
allT=[]
for pi in itertools.permutations(range(3)):allT.append(states(S,pi))
good=True
for _ in range(8):
    k=genkin();d=cert.dterm(th(k),Sm,[tuple(tuple(i+1 for i in J) for J in I[:3]) for I in allT])
    N,rk=leftnull(Mmat(k,S))
    for col in range(6):
        t=[order_sign(tuple(tuple(i+1 for i in J) for J in I))*d[r][col]%P for r,I in enumerate(allT)]
        good&=all(sum(x*y for x,y in zip(n,t))%P==0 for n in N)
print('twelve-supercharge local terms lie in my supersymmetric (cubic) space:',good,' Z1 component index present:',tuple(tuple(i+1 for i in J) for J in I0 if J!=S)==tuple(T3))
# and the total Z1 has no odd part; check the odd part is really nonzero in the N=4 piece
k=genkin();z=Z(k)-Z(swapK(k));l=o.local(th(k));ls=o.local(th(swapK(k)))
print('N=4 piece alone parity-odd part zero?',z%P==0,'; after subtracting 2*local:',(z-2*(l-ls))%P==0)
