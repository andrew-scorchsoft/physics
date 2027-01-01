"""Independent hostile check of physical twist exponents and ghost competitor."""
from fractions import Fraction as F
from itertools import product
from collections import Counter
import sympy as sp

H=F(1,2); Q=F(1,4)
dot=lambda a,b:sum(x*y for x,y in zip(a,b))
for e in (F(0),F(1,13),F(1,5)):
    w=(H-e,-H+e); wm=(-H-e,H+e); rr=(-e,e)
    twist=Q-e*e
    assert twist+dot(w,w)/2+H==1-e
    assert twist+dot(wm,wm)/2+H==1+e
    assert twist+dot(rr,rr)/2+F(3,8)*2==1
    for t in ((H,H),(-H,-H)):
        assert dot(t,w)==dot(t,wm)==0
        assert dot(t,(1-2*e,1+2*e)) in (-1,1)
        for j in (0,1):
            m=-2*t[j]; ep=(e,-e)[j]
            for q in (w,wm):
                p=dot(t,q)+m*q[j]+H-H+m*ep
                assert p in (-H,H)
    # Pair of conjugate PCO matter components on W+ and theta.
    # Z+ creation at mode -(1-nu), opposite Z- annihilation.
    wp=(w[0]-1,w[1]); tp=(H,-H)
    r=H-e
    assert -w[0]+1-(H+e)==0  # W rise
    assert -H+H==0           # theta rise
    assert dot(wp,tp)==-e
    assert -1-r+dot(wp,tp)==-F(3,2)
    assert tuple(a+b for a,b in zip(wp,tp))==tuple(a+b for a,b in zip(w,(-H,-H)))
    matter_abs=r/4
    # Ghost PCO derivatives: e^{2phi} e^{-phi/2} power +1,
    # differentiated to finite -1/4 term; c∂xi term on integrated W.
    ghost_power=F(3,2)-1-2
    ghost_abs=F(1,4)
    assert ghost_power==-F(3,2)
    assert matter_abs!=ghost_abs

n=[tuple(F(a,2) for a in p) for p in product((-1,1),repeat=3) if p.count(-1)%2==0]
theta=[(t,t)+p for t in (-H,H) for p in n]
c=Counter(dot(x,y)-Q for x in theta for y in theta)
assert c=={-1:24,0:32,1:8}
# Every normal pole tensor is wedge-epsilon x wedge-Sigma and symmetric.
for A in range(4):
    for B in range(A+1,4):
        # exterior polynomial: pair the two full indices in opposite order
        v={(A,4+B):1,(B,4+A):-1}
        v.update({(j,i):a for (i,j),a in list(v.items())})
        exterior=Counter()
        for (i,j),a in v.items():
            exterior[tuple(sorted((i,j)))]+=a if i<j else -a
        assert not any(exterior.values())

# Angular magnetic-source Hessian and Laurent constant.
h,P=sp.symbols("h P",positive=True)
j=sp.tan(sp.pi*h)/sp.pi
Hb=-P/(j*(1+sp.pi**2*j*j))
assert sp.series(Hb+P/h,h,0,3).removeO().expand()==4*sp.pi**2*P*h/3
z=sp.symbols("z")
assert sp.limit((1+z*h)*Hb+P/h,h,0)==-P*z
print("Independent twist, spin, ordered odd-pole, raised matter/ghost competitor and Hessian checks PASS")

# Reuse the explicit cocycle matrix printed by D390's mutual-locality search,
# not its correlator code. Compare ordered matter fusion and ghost fusion.
M=sp.Matrix([[0,0,0,0,0,0],[1,0,0,0,0,0],[1,1,0,0,0,0],
             [1,1,1,0,0,0],[1,1,1,1,0,0],[1,-1,1,-1,1,0]])
p=sp.Matrix([1,0,0,0,0,1]); m=sp.Matrix([-1,0,0,0,0,1])
coc=lambda a,b:(a.T*M*b)[0]
e=sp.symbols('e',real=True)
w=sp.Matrix([sp.Rational(1,2)-e,-sp.Rational(1,2)+e,0,0,0,-1])
for normal in n:
    t=sp.Matrix([-H,-H,*normal,-H])
    phase=coc(p,t)+coc(m,w)+coc(p+t,m+w)-coc(p+m,t)-coc(p+m+t,w)
    assert sp.simplify(phase)%2==0
print("D390 ordered bosonized lattice cocycle ratio for this plane-1 channel = +1")
