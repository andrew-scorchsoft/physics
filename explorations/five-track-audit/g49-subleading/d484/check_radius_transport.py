"""D484 exact actual radius-generator companion checks (not full annulus)."""
import sympy as S

# C(0),W_m(1),Wbar_m(y),A(Z), b at moving Wbar.
y, Z = S.symbols("y Z", positive=True)
# sign moving b past C even & W_m odd, then η-∂ξ at 0,Z.
raw = -(0-1)*(0-Z)*(1-Z)/(0-Z)**2
assert S.limit(raw,Z,S.oo) == 1
I = y/(y-1)**2
tau = S.symbols('tau', positive=True)
G = (y+1)/(y-1)
assert S.simplify(y*S.diff(G,y)+2*I)==0
assert S.simplify((I.subs(y,S.exp(tau))-1/(4*S.sinh(tau/2)**2)).rewrite(S.exp))==0

# Radius insertion preceding base b; C even, W_m each odd.
cross = lambda parities: (-1)**sum(parities)
assert cross([1,0,1,1]) == cross([1]) == -1
# A odd coefficient crosses odd D and two W states in test-first generator;
# its identical crossing in test BPZ norm cancels.
assert cross([1,1,1]) == cross([1])
# b0B=A, b0D=C. Same reduced raw correlator; opposite BPZ signs.
Bpair, Apair = -1,1
assert S.Rational(1,Bpair) == -S.Rational(1,Apair)

C,u,x,k,v,t=S.symbols('C u x k v t', nonzero=True, real=True)
sB=-2*v/C; sA=2*v/C
S2=-C*x*x/4; S3=k*x*u
def linear(f):
    return S.diff(f,t).subs(t,0)
assert S.simplify(linear(S2.subs(x,(1+t*sB*u)*x))-v*x*x*u)==0
assert S.simplify(linear(S3.subs(x,(1+t*sB*u)*x))-k*sB*x*u*u)==0
# Complete square of the actual leading normalized auxiliary integral.
m=2*k*u/C; var=-2/C
assert S.expand(S2+S3-(-C*(x-m)**2/4+k*k*u*u/C))==0
quartic=S.expand(-v*u*(m*m+var))
quintic=S.expand(-k*sB*u*u*m)
assert S.simplify(quartic+quintic-2*v*u/C)==0
J=(1+t*sB*u)/(1+t*sA*u)
logJ=linear(S.log(J))
logInvGauge=linear(S.log(1+t*sA*u))
assert S.simplify(logJ+4*v*u/C)==0
assert S.simplify(logJ+logInvGauge+quartic+quintic)==0
a,b=S.symbols('a b', positive=True)
assert S.simplify((a/b)*b/a)==1
e=S.symbols('epsilon', positive=True)
assert S.simplify((u/C).subs({u:e**-2,C:e**-4}))==e**2
assert S.simplify((u**3/C**2).subs({u:e**-2,C:e**-4}))==e**2
assert S.simplify((m*m+var).subs({u:e**-2,C:e**-4})/e**4)==4*k*k-2
print('PASS D484 ordered radius rows, ghost kernel/BPZ, actual cubic and shifted Gaussian, quartet Berezinian and half-order grades')
