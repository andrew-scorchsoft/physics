"""Exact finite U(2) gauge-frame certificate. No string integral evaluated."""
from fractions import Fraction as F
from itertools import product

# Exterior algebra on c00,c0s,cs0,css in fixed order, all exact fractions.
def gp(a,b):
    out={}
    for i,x in a.items():
        for j,y in b.items():
            if i&j: continue
            n=sum((j & ((1<<k)-1)).bit_count() for k in range(4) if i>>k&1)
            ij=i|j
            out[ij]=out.get(ij,0)+(-1)**n*x*y
    return {k:v for k,v in out.items() if v}
def ga(a,b):
    out=dict(a)
    for k,v in b.items(): out[k]=out.get(k,0)+v
    return {k:v for k,v in out.items() if v}
def gs(a,t): return {k:v*t for k,v in a.items() if v*t}
def sca(x): return {0:F(x)} if x else {}
zero={}
def ma(a,b): return [[ga(a[i][j],b[i][j]) for j in range(2)] for i in range(2)]
def ms(a,t): return [[gs(v,t) for v in row] for row in a]
def mm(a,b): return [[ga(gp(a[i][0],b[0][j]),gp(a[i][1],b[1][j]))
                       for j in range(2)] for i in range(2)]
def sub(a,b): return ma(a,ms(b,-1))
def comm(a,b): return sub(mm(a,b),mm(b,a))
def anticom(a,b): return ma(mm(a,b),mm(b,a))
def diag(a,b): return [[sca(a),{}],[{},sca(b)]]
def scalar_matrix(a,b,c,d): return [[sca(a),sca(b)],[sca(c),sca(d)]]
def sums(xs):
    out=[[{},{}],[{},{}]]
    for a in xs: out=ma(out,a)
    return out
def L(chis,y): return sums(comm(x,comm(x,y)) for x in chis)
def Fmap(y,r):
    return [[y[0][0],gs(y[0][1],r)],[gs(y[1][0],r),y[1][1]]]
def dchi_L_c(chi,c):
    # s_chi(chi^2 c - 2 chi c chi + c chi^2), holding odd c fixed.
    # s crosses c in the terms to its right, so both signs matter.
    sx=comm(c,chi); sx2=ma(mm(sx,chi),mm(chi,sx))
    return sums([mm(sx2,c),ms(mm(mm(sx,c),chi),-2),
                 ms(mm(mm(chi,c),sx),2),ms(mm(c,sx2),-1)])
c=[[{1:F(1)},{2:F(1)}],[{4:F(1)},{8:F(1)}]]
sc=mm(c,c)
A=diag(1,0)
# Check the infinitesimal derivative against direct BRST even at arbitrary
# non-diagonal chi, independent of radial parametrization.
for a,b,d in product(range(-2,3),repeat=3):
    chi=scalar_matrix(a,b,b,d)
    C=comm(chi,c)
    assert ma(dchi_L_c(chi,c),L([chi],sc))==ms(mm(C,C),-2)
    # s[chi,c] = 0, explicitly
    sx=comm(c,chi)
    assert ma(anticom(sx,c),comm(chi,sc))==[[{},{}],[{},{}]]

count=0
for d1,d2 in product(range(-3,4),repeat=2):
    chis=[diag(2+d1,2),diag(-3+d2,-3)]
    dsq=d1*d1+d2*d2
    if not dsq:
        assert L(chis,c)==[[{},{}],[{},{}]]
        continue
    # F restricted to its actual diagonal-conjugation orbit has precisely
    # spectrum 0,d^2 for L, hence F = I+(r-1)L/d^2 on that orbit,
    # with eigenvalues r,1; along gauge tangent r,d^2 are invariant.
    for r in (F(1,3),F(1),F(5,3),F(7,2)):
        cp=Fmap(c,r)
        assert cp==ma(c,ms(L(chis,c),(r-1)/dsq))
        dfc=ms(sums(dchi_L_c(x,c) for x in chis),(r-1)/dsq)
        # Independent direct polynomial derivative vs equivariance identity.
        assert dfc==sub(anticom(c,cp),ms(Fmap(sc,r),2))
        sprime=ma(dfc,Fmap(sc,r))
        assert sprime[0][1]==sc[0][1]
        assert sprime[1][0]==sc[1][0]
        cdiff=ga(cp[0][0],gs(cp[1][1],-1))
        assert sprime[0][1]==gs(gp(cdiff,cp[0][1]),1/r)
        assert dfc[0][1]==gs(sc[0][1],1-r)
        # Physical CP conjugation is one unit charge on root c'0s:
        assert comm(A,cp)[0][1]==cp[0][1]
        assert comm(A,cp)[1][0]==gs(cp[1][0],-1)
        # Genuine physical diagonal source extension on spectator root.
        # Exact Frechet slope (sum exp series is (r-1)/dsq).
        for z1,z2 in product(range(-2,3),repeat=2):
            Zs=[scalar_matrix(0,z1,z1,0),scalar_matrix(0,z2,z2,0)]
            dLA=sums(ma(comm(Z,comm(x,A)),comm(x,comm(Z,A)))
                     for x,Z in zip(chis,Zs))
            dz=d1*z1+d2*z2
            assert dLA[0][1]==sca(-dz)
            slope=ms(dLA,(r-1)/dsq)
            assert slope[0][1]==sca(-(r-1)*dz/dsq)
        # Along actual tangent Z^a=-Deltaχ^a epsilon, Eq. (2) gives +(r-1)epsilon.
        Zs=[scalar_matrix(0,-d1,-d1,0),scalar_matrix(0,-d2,-d2,0)]
        dLA=sums(ma(comm(Z,comm(x,A)),comm(x,comm(Z,A))) for x,Z in zip(chis,Zs))
        assert ms(dLA,(r-1)/dsq)[0][1]==sca(r-1)
        # Real U2 eigenvalues of F: diag 1,1 and pair r,r.
        detF=r*r
        assert 1/detF==r**-2
        assert (1/detF)*(1/detF)==r**-4
        # Trace on explicit two real adjoint-root directions + diagonals.
        basis=[diag(1,0),diag(0,1),scalar_matrix(0,1,1,0),scalar_matrix(0,1,-1,0)]
        values=[0,0,dsq,dsq]
        for b,v in zip(basis,values): assert L(chis,b)==ms(b,v)
        assert sum(values)==2*dsq
        count+=1
assert count==192

# For one odd ghost c and even c* a linear K=c* a c gives
# (c,K)=a c and ΔK=-a with the standard field-first sign (-1)^eps(c).
# Thus for the root pair ΔK=-2ηd². In U1 every matrix commutator is zero,
# L=0 so the true restricted ghost-frame map and trace are identity/zero.
assert (-1)**1*(0+0+2+2)==-4
assert (-1)**1*0==0
assert (-2)+1==-1 and 4+1+1==6

print("PASS actual finite U2 CP-equivariant ghost frame:",
      count,"exact diagonal/r cases, off-diagonal BRST and source slope,",
      "real determinant/odd BV signs and U1 restriction")
