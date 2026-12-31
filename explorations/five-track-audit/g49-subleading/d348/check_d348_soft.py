"""D348 ordinary RR/NS mixed scalar disk checks; no full SFT measure."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
import sympy as s
import mpmath as mp

# Exact charge enumeration. All relative cocycle phases are integer multiples of 2π.
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def neg(a): return tuple(-x for x in a)
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def coc(a,b): return sum(a[i]*b[j] for i in range(5) for j in range(i))
def phase(*seq): return sum(coc(a,b) for i,a in enumerate(seq) for b in seq[i+1:])
def parity(b): return 1 if b[0]!=b[1] else -1
for chir in [0,1]:
    spins=[tuple(F(a,2) for a in x) for x in product([-1,1],repeat=5) if x.count(-1)%2==chir]
    for axis in range(2):
        e=tuple(int(i==axis) for i in range(5))
        for r in [(F(1,2),F(-1,2),0,0,0),(F(-1,2),F(1,2),0,0,0)]:
            u=tuple(-2*r[axis]*x for x in e); a=add(r,u)
            # Both real axes have v_u v_-u = 1/2, exactly.
            for weights in [(1/s.sqrt(2),1/s.sqrt(2)),(-s.I/s.sqrt(2),s.I/s.sqrt(2))]:
                assert s.simplify(weights[0]*weights[1]-s.Rational(1,2))==0
                terms=defaultdict(lambda:F(0))
                counts=defaultdict(int)
                for A,B in product(spins,repeat=2):
                    if add(A,B)!=neg(u): continue
                    ex=phase(neg(r),A,B,a)+coc(u,r)-phase(neg(r),r)-coc(A,B)
                    assert ex%2==0
                    assert dot(A,B)==-F(3,4)
                    ab=(dot(A,a),dot(B,a))
                    terms[ab]+=F(parity(B),2)
                    counts[ab]+=1
                assert dict(terms)=={(-F(1,2),F(0)):F(2),(F(0),-F(1,2)):-F(2)}
                assert all(v==4 for v in counts.values())
                # Without the relative D3 spin lift, there would be a spurious pole.
                assert sum(terms.values())==0
                assert sum(F(v,2) for v in counts.values())==4
                # Normal RR component impossible by charge neutrality.
                assert all(neg(u)[i]==0 for i in range(2,5))
        pure=0
        for A,B in product(spins,repeat=2):
            t=add(A,B)
            if t not in [e,neg(e)]: continue
            assert (phase(neg(t),A,B)-coc(A,B))%2==0
            pure+=F(1,2)
        assert pure==8
print('Spin weights, both ten-dimensional conventions, four real tangent axes: +2/−2 mixed, 8 pure.')

u,v,p,k,ap,Q=s.symbols('u v p k alpha Q',nonzero=True)
# u=sqrt(z), v=sqrt(zbar), uv=1. Include the momentum in the RR wave.
mixed=-ap*p/2*(1/u+1/v)*2*p*(1/u-1/v)/(u*u-v*v)
pure=ap*k/2*(u*u-v*v)/(u*u*v*v)*8*k/(u*u-v*v)
assert s.simplify(mixed/pure-p*p/(4*k*k))==0
assert s.simplify((-s.pi**2*ap*k*k/2)*(p*p/(4*k*k))/(s.pi**3)-(Q/(8*s.pi)).subs(Q,-ap*p*p))==0
print('Signed normalisation relative to labelled pure DD reference: +p²/(4 k²), then g Q/(8π).')

# NS analytic continuation using a genuinely two-end convergent regulator x^(−Q/2), (1−x)^δ.
# At δ=0 express all three beta terms in B(a,b), a=−(1+Q)/2, b=−1/2.
a=-(1+Q)/2;b=-s.Rational(1,2)
# 1/2 (1+3x)(1+Q−Qx), times x^(a−1)(1−x)^(b−1)
poly=(1+Q)+(3+2*Q)*a/(a+b)-3*Q*a*(a+1)/((a+b)*(a+b+1))
assert s.simplify(poly/2-4*a/(a+b))==0
print('NS recurrence: I=4 B(a+1,b)=4π Q H(Q).')

mp.mp.dps=60
for q in [mp.mpf('-2.3'),mp.mpf('-.7'),mp.mpf('-.05'),mp.mpf('.03'),mp.mpf('.3')]:
    h=mp.gamma((1-q)/2)/(mp.sqrt(mp.pi)*mp.gamma(1-q/2))
    actual=mp.quad(lambda th:mp.sin(th/2)**(-q),[0,mp.pi/2,mp.pi])
    assert abs(actual-mp.pi*h)<mp.mpf('1e-40')
    # independent endpoint-subtracted NS quadrature; subtract only divergent powers.
    # Near D3 th→0, A th^(−q−2); near DD δ→0, +8 δ^-2.
    A=2*(1+q)*2**q
    e=mp.mpf('1e-18')
    f=lambda th:(5-3*mp.cos(th))*(1+q*(1+mp.cos(th))/2)*mp.sin(th/2)**(-q)/mp.sin(th)**2
    num=mp.quad(f,[e,mp.pi/2,mp.pi-e])-A/(1+q)*e**(-q-1)-8/e
    assert abs(num-4*mp.pi*q*h)<mp.mpf('1e-10'), (q,num,4*mp.pi*q*h)
# Check convergent endpoint regulators directly at nonzero δ.
for q,d in [(mp.mpf('-2.1'),mp.mpf('.9')),(mp.mpf('-1.7'),mp.mpf('1.2'))]:
    aa=-(1+q)/2;bb=d-mp.mpf('.5')
    direct=mp.quad(lambda xx:(1+3*xx)*(1+q-q*xx)*xx**(aa-1)*(1-xx)**(bb-1)/2,[0,.5,1])
    beta=((1+q)*mp.beta(aa,bb)+(3+2*q)*mp.beta(aa+1,bb)-3*q*mp.beta(aa+2,bb))/2
    assert abs(direct-beta)<mp.mpf('1e-18'), (q,d,direct-beta)
print('Independent RR integral, NS subtraction and two-end beta regularisation passed.')
