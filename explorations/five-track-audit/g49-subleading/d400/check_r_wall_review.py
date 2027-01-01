"""Independent D400 Ramond local factor tests (not full BV transport)."""
import itertools
import mpmath as mp
import sympy as s

# Grassmann Wick in eta b (-c dc): explicit signs of crossing and
# rearranging residual eta,c into c eta.
fields=["eta","b","c","dc"]
def bcontract(partner):
    i=fields.index("b");j=fields.index(partner)
    rem=[x for k,x in enumerate(fields) if k not in [i,j]]
    assert rem[0]=="eta"
    sign=(-1)**(j-i-1) # bring b and partner together
    sign*=-1 # eta -> back past residual c or dc
    sign*=-1 # sign of BPZ dual
    return sign
assert bcontract("dc")==-1
assert bcontract("c")==1
z,al,ph=s.symbols("z al ph",positive=True)
assert s.series(-s.diff(bcontract("dc")*z**3/z**2,z)/4,z,0,1).removeO()==s.Rational(1,4)
assert s.series(-s.diff(bcontract("c")*z**3/z,z)/4,z,0,1).removeO()==0
R,e=s.symbols("R e")
assert s.diff((R-(R+e))*R*(R+e),e).subs(e,0)/R**2==-1
xt=s.sqrt(8)*ph; dx=s.pi*s.sqrt(al/2)*xt
assert s.simplify(dx**2/(4*s.pi**2*al))==ph**2

# Multiply explicit charged correlators at finite R. Operators ordered at
# (R,A,B,0). Chosen analytic continuation keeps negative B complex.
mp.mp.dps=50
def factors(pos,charge,sign):
    ans=mp.mpc(1)
    for i,j in itertools.combinations(range(len(pos)),2):
        ans*=mp.mpc(pos[i]-pos[j])**(sign*charge[i]*charge[j])
    return ans
def local_product(R,A,B,P,s0):
    pos=[R,A,B,0]
    # one active boson and four spectator spin-pair contractions
    matter=sum(factors(pos,[-s0,zeta,-zeta,s0],1) for zeta in [-1,1])/2 / R
    ghost=factors(pos,[mp.mpf(".5"),-1,-1,mp.mpf("-.5")],-1)
    bc=(R-A)*R*A
    xid=(P-A)/((R-P)*(R-A))
    return (-B)*mp.mpf(8)/4*matter*ghost*bc*xid
for A,B,P in [(1.3,.4,.9),(1.3,-.4,.9),(1.3,-.4,-.7)]:
    A,B,P=map(mp.mpf,map(str,(A,B,P)))
    target=-(A+B)/(A-B)**2*(P-A)
    for s0 in [mp.mpf(".5"),mp.mpf("-.5")]:
        result=local_product(mp.mpf("1e12"),A,B,P,s0)
        assert mp.almosteq(result,target,rel_eps=mp.mpf("1e-10"),abs_eps=mp.mpf("1e-10")),(result,target)
print("R dual ghost Wick, displacement N²=8 and finite R factors: pass")

# independent inverse-coordinate and contour Laurent moments
A,B,P,c1,c4=s.symbols("A B P c1 c4",nonzero=True)
M=(A+B)/2; F=(A+B)/(A-B)**2
for sign in [-1,1]:
    nxt=(F*(P-M)).subs({A:sign/A,B:sign/B,P:sign/P},simultaneous=True)
    assert s.simplify(nxt-F*(A*B/P-M))==0
a,b,c,w=s.symbols("a b c w",nonzero=True)
# allow a nontrivial analytic local coordinate beyond its Laurent constants
Pinf=a/w+c4+c*w
Pzero=1/(b/w+c1+c*w)
assert s.series((Pinf+A*B/Pinf),w,0,1).removeO().coeff(w,0)==c4
assert s.series((Pzero+A*B/Pzero),w,0,1).removeO().coeff(w,0)==A*B*c1
tree=-F*(c4+A*B*c1-2*A-2*B)/4
ann=4*F*(c4+A*B*c1-2*A-2*B)
print("inverse-coordinate algebra and Laurent constant terms: pass")

# derive rational integrands from the actual stated local geometry. Integrate
# by antiderivative evaluation independently of the MEASURE-WARD implementation.
t,ep,f=s.symbols("t ep f",positive=True)
c=s.Rational(1,2)+t*(1-t)*(1-2*t)/4
geom=[(1-t,1-c,(1-c)/(1-t),2),
      ((t-1)/t,1-c/t,(c-t)/(1-t),-1)]
def reduce(weight):
    rows=[]
    for bb,cc4,cc1,orient in geom:
        form=weight.subs({A:1,B:bb,c1:cc1,c4:cc4})
        rows.append(s.factor(-orient*form*s.diff(bb,t)/bb))
    return rows
w1,w2=reduce(ann)
l1,l2=reduce(tree)
F1=-4*t*t+20*t+48/t+8*s.log(1-t)
F2=-8*t**3/3+4*t*t-18*t-4*s.log(1-t)+4*s.log(t)
assert s.simplify(s.diff(F1,t)-w1)==0
assert s.simplify(s.diff(F2,t)-w2)==0
W=s.limit(F1.subs(t,1-ep)-F1.subs(t,s.Rational(1,2))+F2.subs(t,1-ep)-F2.subs(t,ep),ep,0,dir="+")
# Independently integrate the local tree ratio (rather than dividing the number W)
L=s.limit(s.expand_complex(s.integrate(l1,(t,s.Rational(1,2),1-ep))+s.integrate(l2,(t,ep,1-ep))),ep,0,dir="+")
assert s.simplify(W+173/s.Integer(3)-8*s.log(2))==0
assert s.simplify(L-s.Rational(173,48)+s.log(2)/2)==0
assert s.simplify(W+16*L)==0
assert s.simplify(s.limit(F1.subs(t,1-f*ep)-F1.subs(t,1-ep),ep,0,dir="+")-8*s.log(f))==0
print("matched W,l:",W,L,"; unmatched endpoint shift 8 log f: pass")
