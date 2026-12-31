"""Independent chart and leading M0 calibration for the prior six-open construction.
Imports actual primary M3 implementation in check_prior, no fitted coefficient.
"""
import sympy as s
import check_prior as p
e=s.Symbol('e')
O=(0,5,2,4,3,1);Q=(0,2,4,3,1,5)
for base,expected in [
    (((1,2),(2,-1),(1,3),(-2,1)),(s.Rational(16,875),-s.Rational(1,35))),
    (((2,1),(1,-3),(3,2),(1,-4)),(-s.Rational(2,21609),s.Rational(2,441)))]:
    L,D,P=p.chart(e,base)
    ym=[p.exact_A3(o,L,D,P,e,m3=False) for o in (O,Q)]
    assert tuple(ym)==expected
    op3=[p.exact_A3(o,L,D,P,e,m3=True) for o in (O,Q)]
    for o in (O,Q):
        for m3 in (False,True):
            assert p.exact_A3(o,L,D,P,e,split_sign=1,m3=m3)==0
    S=(P[0]+P[1]).det().subs(e,0)
    T=(P[1]+P[4]+P[5]).det().subs(e,0)
    U=(P[0]+P[4]+P[5]).det().subs(e,0)
    N=(p.wedge(L[0],L[1])**4*p.wedge(D[0],D[4])**2*p.wedge(D[1],D[4])**2).subs(e,0)
    assert S+T+U==0
    m=lambda z:S*(S*z[0]-T*z[1])/2
    M0,M3=m(ym),m(op3)
    assert M0*S*T*U/N==128 and M3/N==-16
    # Scalar Fourier projection: each split eta=b/sqrt2; coefficient /4.
    # Physical q=2 ksplit => target [1q]^2[2q]^2 is 4 N_split.
    M0norm=M0/4; Nphys=4*N
    assert M0norm/(Nphys/(S*T*U))==8
    # Matrix data use s_ij=α' (ki+kj)^2 in mostly plus. Our split code
    # determinant is -(ki+kj)^2. α'=2 in Eq (3.38) Stieberger chart.
    M3norm=-8*M3/4
    assert M3norm/Nphys==8
    assert M3norm/M0norm==S*T*U
    print('exact independent fixture',base,'YM',ym,'M3',op3,'s,t,u',S,T,U,
          'calibrated ratios',M0norm*S*T*U/Nphys,M3norm/Nphys)
# Independent four-point Veneziano sign: each homogeneous odd-weight term
# changes sign under s_mostly_plus=-s_phys. Γ series logs at cubic:
x,y=s.symbols('x y')
assert s.expand(-((x+y)**3-x**3-y**3)/3 + x*y*(x+y))==0
print('Two exact disk fixtures, both NSNS plus projections, leading calibration and invariant sign pass.')
# Author's primary P2 first row (6ptP2P6 lines 0-2), reproduced here
# to check the sine-kernel ζ2 term and the magnitude of the slope conversion.
def p2row(s12,s13,s14,s23,s24,s25,s34,s35,s45):
    return [-s12*(s23+s24+s25)-(s14+s24+s34)*s45-(s12+s13+s23)*(s34+s35+s45),
            (s14+s24)*s35,s13*(s24+s25),s13*s25,s14*s35,-s14*s25]
for base in [((1,2),(2,-1),(1,3),(-2,1)),((2,1),(1,-3),(3,2),(1,-4))]:
    L,D,P=p.chart(e,base)
    a,b=[p.exact_A3(o,L,D,P,e,m3=False) for o in (O,Q)]
    old=p.m3row; p.m3row=p2row
    aa,bb=[p.exact_A3(o,L,D,P,e) for o in (O,Q)]
    p.m3row=old
    S=(P[0]+P[1]).det().subs(e,0); T=(P[1]+P[4]+P[5]).det().subs(e,0)
    # P2 even degree scales by +4; sine factors produce the remaining ζ2 pieces.
    m2=S*(S*(4*aa-s.Rational(5,4)*S*S*a)-T*(4*bb-(S*S/4+T*T)*b))/2
    assert m2==0
    print('Primary P2 partials',aa,bb,'full ζ2 p6 coefficient vanishes exactly.')
