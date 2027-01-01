"""Exact, local five-boundary-puncture checks, not a physical sewn amplitude."""
import sympy as sp
from itertools import permutations

r, x, z, u, v, p, q, a = sp.symbols("r x z u v p q a")
# SWY A.22/24/31 and B.3, normal DD spectator, h=0.
# c correlator c(x) c'(x) c(z) = -(x-z)^2.
aa = sp.symbols("aa")
def bc3(A, B, C):
    return (A-B)*(B-C)*(A-C)
assert sp.diff(bc3(x, aa, z), aa).subs(aa, x) == -(x-z)**2
# In external-first order c(r),c(x),c'(x),c(z),b,
# moving b to c(r) is - and to c'(x) is -.
Bpos = (x-z)**2
Bradius = -(r-x)*(r-z)*(x-z)

# e^phi exponential factors, then normal DD psi pair and unexcited BCC/spin pair.
positions = [r,x,z,u,v]
charges = [-2,-1,-1,1,1]
assert sum(charges) == -2
Kphi = sp.prod((positions[i]-positions[j])**(-charges[i]*charges[j])
                for i in range(5) for j in range(i+1,5))
K = Kphi/((x-z)*(u-v))
# ηξ order is dξ(r), η(u), η(v), ξ(p), after separating bc.
G = -1/((r-u)**2*(v-p)) + 1/((r-v)**2*(u-p))
# An independent Pfaffian pairing of the four odd fields.
M = sp.Matrix([[0,-1/(r-u)**2,-1/(r-v)**2,0],
               [1/(r-u)**2,0,0,1/(u-p)],
               [1/(r-v)**2,0,0,1/(v-p)],
               [0,-1/(u-p),-1/(v-p),0]])
assert sp.factor((M[0,1]*M[2,3]-M[0,2]*M[1,3]+M[0,3]*M[1,2])-G)==0
# Two raised mixed legs both use their ghost branches, (-1/4)^2.
def delta(B):
    return sp.factor(B*K*(G-G.subs(p,r))/16)
V=delta(Bpos)
F=(x-u)*(z-u)*(x-v)*(z-v)
C=-F/(16*(p-u)*(p-v)*(u-v))
assert sp.factor(V-C*(p-r)**2/((r-x)**2*(r-z)**2)) == 0
Vr=delta(Bradius)
assert sp.factor(Vr + V*(r-x)*(r-z)/(x-z)) == 0
# Actual fixture with all punctures distinct; PCO movement does not cross any.
fixture={x:0,z:1,u:2,v:3,r:sp.Rational(3,2),p:sp.Rational(7,4)}
assert V.subs(fixture)==sp.Rational(4,15)
assert Vr.subs(fixture)==sp.Rational(1,5)
# No singularity at attachment. The quadratic zero needs the difference,
# not the raw vertical primitive.
assert V.subs(p,r)==0
assert sp.diff(V,p).subs(p,r)==0
# Residues of V along the Y/spectator collision collars. These are
# *vertical primitive* residues, not the complete physical projection.
resx = sp.factor(C*sp.diff((p-r)**2/(r-z)**2,r).subs(r,x))
resz = sp.factor(C*sp.diff((p-r)**2/(r-x)**2,r).subs(r,z))
assert sp.factor(resx+resz)==0
assert resx.subs(fixture)!=0
# Parent local-coordinate radius factor for attached-Y cubic sewing.
# SWY B.1 daughter f1 and the local coordinate w2 inverse map (B.5).
t=sp.symbols('t')
daughter=2*t/(2*a+t)
wchild=2*a*(daughter-1)/(daughter+1)
wparent=sp.factor(-q/wchild)
assert sp.factor(wparent.subs(t,0)-q/(2*a))==0
assert sp.factor(sp.diff(wparent,t).subs(t,0)-q/a**2)==0
# Independent test at daughter infinity. Use inverted z coordinate 1/z=f1(t)
# (B.1 f3 differs in higher derivatives, but |f3^{-1}'(0)|=1/a).
inverse_daughter=2*t/(t-2*a)    # 1/f3(t), derivative -1/a
wc3=2*a*(1-inverse_daughter)/(1+inverse_daughter)
wp3=sp.factor(-q/wc3)
assert sp.factor(sp.diff(wp3,t).subs(t,0)-q/a**2)==0
# arbitrary regular parent chart; only its radius survives.
rho, b, c=sp.symbols('rho b c', positive=True)
P=rho*wparent+b*wparent**2+c*wparent**3
assert sp.factor(sp.diff(P,t).subs(t,0)/q).subs(q,0)==rho/a**2
# Fibre FP at either comparable endpoint: log rho_near/rho_far -log q.
# This is a statement about common positive radii, not a completed cell.
assert sp.expand_log(sp.log(1/a**2),force=True)==-2*sp.log(a)
# Quotient orientation: derivative of physical angle w.r.t. SFT angle.
A0, e, R = sp.symbols('A0 e R', positive=True)
A=A0*(1+e*R)
raw_volume=2*sp.pi/A
ref_volume=2*sp.pi/A0
assert sp.simplify(ref_volume/raw_volume-(1+e*R))==0
print("exceptional five-point compact vertical form, collar jump, quotient sign: pass")
print("fixture position 4/15 and antifield radius 1/5 (stripped)")
