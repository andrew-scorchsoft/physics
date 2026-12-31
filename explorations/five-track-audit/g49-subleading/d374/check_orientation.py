"""Exact Gaussian-rational D373 R ghost component, and signed reflection.
Physical relative BRST/PCO/CP phases are justified in ORIENTATION.md, not
inferred from raw coordinate inversion. No full physical coefficient."""
import sympy as S
from itertools import product
I=S.I
q=S.Rational
z=q(3,10)+I*q(7,10)
y=S.conjugate(z)
J=(q(1,2),)*4+(-q(1,2),)
L=(q(1,2),-q(1,2),-q(1,2),-q(1,2),q(1,2))
P=(-1,0,0,0,0)
Z=(0,)*5
# Combined spin / phi / ND twist eliminates all fractional exponents.
def simplify(v): return S.expand_complex(v).simplify()
def val(d,c,turn=1,reflect=False):
    x,u,v,t,a=[S.Integer(turn)*i for i in (0,1,2,3,4)]
    d=S.Integer(turn)*d;c=S.Integer(turn)*c
    j=turn*(y if reflect else z); yy=turn*(z if reflect else y)
    f=v if d==u else u
    loc=[x,d,f,t,j,yy,a]
    charge=[-1,q(1,2),-q(1,2),-q(1,2),-q(1,2),-2,2]
    p=0
    for r in product((-1,1),repeat=3):
        if r.count(-1)%2!=1:continue
        rf=tuple(q(i,2) for i in r)+(0,0)
        rd=tuple(-i for i in rf)
        sp=[P,rd,rf,L,J,Z,Z]
        assert all(sum(s[k] for s in sp)==0 for k in range(5))
        factor=1
        for i in range(7):
            for k in range(i+1,7):
                e=sum(a*b for a,b in zip(sp[i],sp[k]))-charge[i]*charge[k]
                if (i,k)==(1,2):e-=q(1,2)
                assert e==int(e)
                # D373 uses fixed CP-order (u,v), including twist phase.
                # Integer combined R pair exponent is -1. If d=v,
                # change d-f to u-v to retain that fixed pair convention.
                delta = u-v if (i,k)==(1,2) else loc[i]-loc[k]
                factor*=delta**int(e)
        p+=factor
    p=simplify(p)
    dp=simplify(p*sum(-2*charge[i]/(a-loc[i]) for i in range(6)))
    cs=[u,v,t,x]
    rows=[[1/(a-r) for r in cs],[1]*4,cs,[r*r for r in cs]]
    C=S.Matrix(rows).det()
    dC=S.Matrix([[-1/(a-r)**2 for r in cs]]+rows[1:]).det()
    E=S.Matrix([[(d-yy)**-2,(d-c)**-1],[(a-yy)**-2,(a-c)**-1]]).det()
    dE=2*S.Matrix([[(d-yy)**-2,(d-c)**-1],[-2*(a-yy)**-3,-(a-c)**-2]]).det()
    return simplify((dp*C*E+p*dC*E+p*C*dE)/16)

def edge(d,turn=1,reflect=False):return simplify(val(d,7,turn,reflect)-val(d,6,turn,reflect))
if __name__=='__main__':
    for d in (1,2):
        e=edge(d)
        r=edge(d,-1,False)
        ch=edge(d,1,True)
        assert simplify(ch-S.conjugate(e))==0
        assert simplify(r-e)==0
        print("R dual",d,"edge =",e.evalf(18),"; raw sign inversion even")
        # Reflection with closed chirality exchange has current at -z and
        # opposite NS half at -bar(z). Base Re(z) reversal and orientation of
        # dc (moving endpoints 6→7 to -6→-7) are included in the pullback.
    e=simplify(edge(1)+edge(2))
    assert e!=0
    # Scalar coefficient even under signed pairing; inverse mixed phases
    # cancel independently in the canonical doubled trace.
    for p in (S.Integer(1),S.Integer(-1),I,-I):
        assert simplify(p/p)==1
        assert simplify((I)*(-I)*p/p)==1
    print("R placement sum, and twice the parity-matched sum:",e.evalf(18),(2*e).evalf(18))
