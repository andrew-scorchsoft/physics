"""Exact tree disk benchmark: first M3 row from author-hosted 6ptP2P6,
CSW NMHV component, regularized two simultaneous collinear splits.
No numerical extrapolation is needed for the final identities.
"""
from itertools import permutations
import sympy as sp
from functools import lru_cache
# 6ptP2P6, first row M3s
def m3row(s12,s13,s14,s23,s24,s25,s34,s35,s45):
    return [
    s12**2*(s23+s24+s25)+((s12+s13+s14+s23+s24+s34)**2-(s12+s13+s23)*(s12+s13+s23+2*s34))*s45+(s14+s24+s34)*s45**2+(s12+s13+s23)*(s34+s35+s45)*(s12+s13+s23+s34+s35+s45)+s12*(2*s23*(-s34-s35)+2*s34*s45-2*(s23+s24+s34)*s45-(s34+s35+s45)**2+(s23+s24+s25+s34+s35+s45)**2),
    s35*(2*s12*s24+(-s14-s24)*(2*s12+2*s13+s14+2*s23+s24+3*s34+s35+2*s45)),
    s13*(s23**2+s23*(s12+s13+s23)+s12*(-s24-s25)-2*s23*s45-2*s34*s45+2*(s23+s24+s34)*s45+2*s23*(s34+s35+s45)+(s12+s13+s23)*(s34+s35+s45)+(s34+s35+s45)**2-(s12+s13+s23)*(s23+s24+s25+s34+s35+s45)-(s23+s24+s25+s34+s35+s45)**2),
    -(s13*s25*(2*s12+s13+s23+s24+s25+2*(s23+s24+s34)+2*s35+2*s45)),
    s14*s35*(-2*s12-2*s13-s14-s24-s34-2*(s23+s24+s34)-s35-2*s45),
    s14*s25*(2*s12+2*s13+s14+3*s23+3*s24+s25+3*s34+2*s35+2*s45)
    ]
def wedge(a,b):return a[0]*b[1]-a[1]*b[0]
def chart(t,base=((1,2),(2,-1),(1,3),(-2,1))):
    L3,L5,D3,D5=base
    # L1,L2 identity. At split L3=L4, D3=D4 and L5=L6,D5=D6.
    L=[sp.Matrix(x) for x in [(1,0),(0,1),(L3[0]+2*t,L3[1]-t),(L3[0]-t,L3[1]+3*t),(L5[0]+t,L5[1]+t),(L5[0]-3*t,L5[1]+2*t)]]
    D=[None,None]+[sp.Matrix(x) for x in [(D3[0]+t,D3[1]+2*t),(D3[0]+3*t,D3[1]-t),(D5[0]-t,D5[1]+t),(D5[0]+2*t,D5[1]-3*t)]]
    P=[None,None]+[L[i]*D[i].T for i in range(2,6)]
    tot=sum(P[2:],sp.zeros(2));D[0]=-tot[0,:].T;D[1]=-tot[1,:].T;P[0]=L[0]*D[0].T;P[1]=L[1]*D[1].T
    assert sum(P,sp.zeros(2)).applyfunc(sp.expand)==sp.zeros(2)
    return L,D,P
def YM(order,L,D,P,ref=(2,5),split_sign=-1):
    # tree NMHV CSW sum; indices zero-based
    dc=sp.prod(wedge(L[a],L[b]) for a,b in zip(order,order[1:]+order[:1]))
    acc=0
    for a in range(6):
        for length in (2,3,4):
            I=tuple(order[(a+i)%6] for i in range(length))
            J=tuple(x for x in order if x not in I)
            if min(I)>min(J):continue # once per complement class
            p=sum([P[i] for i in I],sp.zeros(2))
            lp=p*sp.Matrix(ref)
            pre=order[(a-1)%6];start=I[0];end=I[-1];post=order[(a+length)%6]
            w=lambda i:wedge(lp,L[i]) if i in I else 0
            # specialize eta3=theta, eta4=sign*theta.
            # δ^2(Q)δ(S) coefficient in (eta1, eta2, theta) per R.
            lv=L[2]+split_sign*L[3]
            x=wedge(L[0],L[1])*(w(2)+split_sign*w(3))-wedge(L[0],lv)*w(1)+wedge(L[1],lv)*w(0)
            f=x**4*wedge(L[pre],L[start])*wedge(L[end],L[post])
            den=p.det()*wedge(L[pre],lp)*wedge(lp,L[start])*wedge(L[end],lp)*wedge(lp,L[post])*dc
            if den==0:raise ValueError((order,I,ref))
            acc+=f/den
    return sp.factor(acc)
def A3(order,L,D,P,ref=(2,5),split_sign=-1):
    f=lambda i,j: (P[order[i-1]]+P[order[j-1]]).det()
    m=m3row(*[f(i,j) for i,j in ((1,2),(1,3),(1,4),(2,3),(2,4),(2,5),(3,4),(3,5),(4,5))])
    return sp.factor(sum(c*YM((order[0],*perm,order[4],order[5]),L,D,P,ref,split_sign) for c,perm in zip(m,permutations(order[1:4]))))
def exact_laurent_ratio(num,den,t):
    """Coeff of Laurent powers floor..0 via formal division."""
    n=sp.Poly(num,t);d=sp.Poly(den,t)
    if n.is_zero:return {}
    a=min(k[0] for k,v in n.terms());b=min(k[0] for k,v in d.terms())
    start=a-b
    if start>0:return {}
    out={}
    for k in range(start,1):
        r=n.nth(k+b)
        r-=sum(d.nth(b+j)*out[k-j] for j in range(1,k-start+1))
        out[k]=sp.cancel(r/d.nth(b))
    return out
def exact_A3(order,L,D,P,t,ref=(2,5),split_sign=-1,m3=True):
    f=lambda i,j: sp.expand((P[order[i-1]]+P[order[j-1]]).det())
    m=m3row(*[f(i,j) for i,j in ((1,2),(1,3),(1,4),(2,3),(2,4),(2,5),(3,4),(3,5),(4,5))])
    acc={}
    if m3: terms=zip(m,permutations(order[1:4]))
    else: terms=[(1,order[1:4])]
    for coeff,perm in terms:
        o=(order[0],*perm,order[4],order[5])
        poly=lambda e: sp.Poly(e,t)
        dc=sp.prod(poly(wedge(L[a],L[b])) for a,b in zip(o,o[1:]+o[:1]))
        for a in range(6):
            for length in (2,3,4):
                I=tuple(o[(a+i)%6] for i in range(length))
                J=tuple(x for x in o if x not in I)
                if min(I)>min(J):continue
                p=sum([P[i] for i in I],sp.zeros(2))
                lp=(p*sp.Matrix(ref)).applyfunc(sp.expand)
                pre=o[(a-1)%6];start=I[0];end=I[-1];post=o[(a+length)%6]
                w=lambda i:wedge(lp,L[i]) if i in I else 0
                lv=L[2]+split_sign*L[3]
                x=wedge(L[0],L[1])*(w(2)+split_sign*w(3))-wedge(L[0],lv)*w(1)+wedge(L[1],lv)*w(0)
                f=poly(coeff)*poly(x)**4*poly(wedge(L[pre],L[start]))*poly(wedge(L[end],L[post]))
                den=poly(p.det())*poly(wedge(L[pre],lp))*poly(wedge(lp,L[start]))*poly(wedge(L[end],lp))*poly(wedge(lp,L[post]))*dc
                # Expand factors via Poly multiplication rather than full symbolic expression where possible
                if sp.Poly(den,t).is_zero:raise ValueError((o,I,ref))
                for k,v in exact_laurent_ratio(f,den,t).items():acc[k]=acc.get(k,0)+v
    assert all(sp.cancel(v)==0 for k,v in acc.items() if k<0),acc
    return sp.cancel(acc.get(0,0))

if __name__ == "__main__":
    e,x=sp.symbols('e x')
    O=(0,5,2,4,3,1)
    Q=(0,2,4,3,1,5)
    generic=((1,1),(1,x),(1,0),(0,1))
    for base in [((1,2),(2,-1),(1,3),(-2,1)),
                 ((3,1),(1,-2),(2,1),(-1,4)),generic]:
        L,D,P=chart(e,base)
        L0=[v.subs(e,0) for v in L]; D0=[v.subs(e,0) for v in D]
        S=(P[0]+P[1]).det().subs(e,0)
        T=(P[1]+P[4]+P[5]).det().subs(e,0)
        U=-S-T
        assert sp.cancel((P[1]+P[2]+P[3]).det().subs(e,0)-U)==0
        target=wedge(L0[0],L0[1])**4*wedge(D0[0],D0[4])**2*wedge(D0[1],D0[4])**2
        # Both partial string amplitudes after all CSW/BCJ sums have
        # zero negative Laurent coefficients in the collinear regulator.
        a=exact_A3(O,L,D,P,e); b=exact_A3(Q,L,D,P,e)
        a0=exact_A3(O,L,D,P,e,m3=False); b0=exact_A3(Q,L,D,P,e,m3=False)
        M3=sp.cancel(S*(S*a-T*b)/2)
        M0=sp.cancel(S*(S*a0-T*b0)/2)
        assert sp.cancel(M3+16*target)==0
        assert sp.cancel(M0*S*T*U-128*target)==0
        assert sp.cancel(8*M3+S*T*U*M0)==0
        # Projecting onto NSNS even-degree split states instead of pure
        # difference^4 adds the sum^4 projection, which vanishes exactly.
        assert exact_A3(O,L,D,P,e,split_sign=1)==0
        assert exact_A3(Q,L,D,P,e,split_sign=1)==0
        print("shape",base,"A3 partials",a,b,"ratio M3/M0",sp.factor(M3/M0))
        if base == generic:
            assert sp.cancel(a+16*(x+1)/(x*(x-1)**2))==0
            assert sp.cancel(b-16/x)==0
            assert sp.cancel(M3+256)==0
            assert sp.cancel(M0+32/(x*(x-1)))==0
    # Independent CSW reference check at generic noncollinear regulated chart.
    L,D,P=chart(sp.Rational(1,13))
    for order in [O,Q]:
        assert YM(order,L,D,P)==YM(order,L,D,P,ref=(3,11))
        assert A3(order,L,D,P)==A3(order,L,D,P,ref=(3,11))
    print("all exact disk Laurent and CSW reference checks passed")
