"""Exact local mixed BCC spectrum and physical bottom flux curvature.
Uses Billo et al hep-th/0511036, equations 3.22–35, 3.47–49.
Does NOT compute the full theta^8 disk or its vertical/contact completion.
"""
import itertools
import sympy as s

half = s.Rational(1, 2)
e, h, x, y, P = s.symbols("e h x y P", positive=True)
eps = (e, -e)
theta_tangent = ((half, half), (-half, -half))
normal_spin = tuple(tuple(half*i for i in sign)
                    for sign in itertools.product((1,-1),repeat=3)
                    if sign[0]*sign[1]*sign[2] == 1)
# NS ground and its doubly-excited (also GSO-surviving) partner.
qplus = (half-e, -half+e)
qminus = (-half-e, half+e)

def twist_weight(eps, charges):
    return s.simplify(sum(s.Rational(1,8) - z*z/2 + q*q/2
                          for z,q in zip(eps,charges)))

assert twist_weight(eps,qplus) + half == 1-e
assert twist_weight(eps,qminus) + half == 1+e
assert twist_weight(eps,tuple(-z for z in eps)) + s.Rational(3,4) == 1
# Add the DD stretch weight h. At bias e=h, the physical external NS pole,
# opposite retained NS state and R sector have inverse propagators 0,2h,h.
assert tuple(s.simplify(z.subs(e,h)) for z in (h-e,h+e,h+0*e)) == (0,2*h,h)

bare, raised_tangent, raised_normal, raised_uncontracted = set(),set(),set(),set()
for orient in (1,-1):
    ee = tuple(orient*z for z in eps)
    for baseq in (qplus,qminus):
        q = tuple(orient*z for z in baseq)
        for st, sn in itertools.product(theta_tangent,normal_spin):
            dot = sum(a*b for a,b in zip(st,q))
            bare.add(s.simplify(dot-half))
            # PCO matter current: fermion flips charge in one plane, paired
            # with derivative of the opposite complex charge. Its leading
            # twisted-boson exponent is -1/2 + m eps_j.
            for j in (0,1):
                m=-2*st[j]
                a=s.simplify(dot+m*q[j]+half-half+m*ee[j])
                raised_tangent.add(a)
                assert a in (-half,half)
            # Normal derivative acts on DD momentum e^(ik_chi X); its leading
            # contraction has a simple pole, and W has no normal spin charge.
            raised_normal.add(s.simplify(dot+half-1))
            raised_uncontracted.add(s.simplify(dot+half))
            # Relative ND spin lift, for theta chiral tangent pair.
            relative_lift=s.simplify(s.exp(s.I*s.pi*sum(
                a*(1-2*z) for a,z in zip(st,ee))))
            assert relative_lift == -1
assert bare == {-half}
assert raised_tangent == {-half,half}
assert raised_normal == {-half}
assert raised_uncontracted == {half}

# The common angle coordinate: |J| = sqrt(h² + 2 P xy) because
# A²=B²=0, tr(AB)/2=P, both transverse to bias. Use physical F coordinate j
# normalized by j=tan(pi J)/pi. Distinguish the pole *root*, not raw L0*Z.
angle_root=h-s.sqrt(h*h+2*P*x*y)
Hangle=s.diff(angle_root,x,y).subs({x:0,y:0})
assert s.simplify(Hangle+P/h)==0
j0=s.symbols("j0", positive=True)
physical_root=h-s.atan(s.pi*s.sqrt(j0*j0+2*P*x*y))/s.pi
Hflux=s.simplify(s.diff(physical_root,x,y).subs({x:0,y:0}))
assert s.simplify(Hflux + P/(j0*(1+s.pi**2*j0*j0))) == 0
Hbias=Hflux.subs(j0,s.tan(s.pi*h)/s.pi)
assert s.limit(Hbias+P/h,h,0,dir='+') == 0
assert s.limit((Hbias+P/h)/h,h,0,dir='+') == 4*s.pi**2*P/3
print("actual NS pole roots (on bias): W+, W-, R = 0,2h,h")
print("single-current bare / raised tangent / raised normal exponents:",
      bare,raised_tangent,raised_normal)
print("relative undotted spin lift -1 for both orientations")
print("bottom root Hessian:", Hangle, "; physical flux:", Hflux)
print("finite part =",s.limit(Hbias+P/h,h,0,dir='+'),
      "; linear part =",s.limit((Hbias+P/h)/h,h,0,dir='+'))

# Constant flux gluing chiral frame. Example representative in two orthogonal
# tangent planes with opposite b. The common scalar factor is even in flux;
# the linear rotation of two triplets cancels in their trace.
b,t=s.symbols("b t", real=True)
F=s.Matrix([[0,b,0,0],[-b,0,0,0],[0,0,0,-b],[0,0,b,0]])
I=s.eye(4)
assert F*F == -b*b*I
R=(I-F)*(I+F).inv()
E=(I+R)/2
assert s.simplify(E.T*E-(I/(1+b*b)))==s.zeros(4)
assert s.simplify(E-(I-F)/(1+b*b))==s.zeros(4)
Z=s.diag(1,-1)
A=s.Matrix([[0,2],[0,0]])
B=A.T
dA=Z*A-A*Z
dB=Z*B-B*Z
assert s.trace(dA*B+A*dB)==0
assert s.simplify(s.diff(s.trace((A+t*dA)*(B+t*dB)),t).subs(t,0))==0
print("local D3 chiral frame: even scalar; opposite dotted rotation leaves pair invariant")
