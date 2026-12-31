"""Independent D315 endpoint, slope and pure-state checks. Run with SymPy and mpmath."""
import sympy as s
import mpmath as mp

a,A,B,q,u=s.symbols("a alpha B q u",real=True,nonzero=True)
def F(w):
    return (w-2*A)/(w+2*A)
z,t=F(q*(s.I*a-B)),F(q*(-s.I*a-B))
Y=F(-q/u)
# Only the second move changes. At stationary s=0 the D' factor is ZT.
# Average the initial two choices. f below is end minus start, by integrating +d xi from Agmon D.20.
f=-1/Y+(1/z+1/t)/2
edge=s.cancel(-z*t*f/4 * 2*s.I/(z-t))
J=-edge
assert s.cancel(J-((2*A*B+(a*a+B*B)*q)*u-2*A-B*q)/(4*a*(2*A*u+q)))==0
inner=J.subs(u,0)
jump=s.cancel(((u+q/(2*A))*J/u)).subs(u,-q/(2*A))
outer=s.cancel(inner+jump)
assert s.cancel(inner+A/(2*a*q)+B/(4*a))==0
assert s.cancel(outer-B/(4*a)-(a*a+B*B)*q/(8*A*a))==0
sy=s.cancel((J+J.subs(u,-u))/2)
assert s.cancel(sy.subs(q,0)-B/(4*a))==0
sew=(-s.S.One/4)*(-2)*(-1/(2*a*u/(1-B*u)))
assert s.cancel(edge.subs(q,0)+sew)==0
print('Exterior average and interior control, stripped:',outer,inner)

mp.mp.dps=45
m=mp.mpf
# Real regular maps. Closed images have |u|=1/sqrt(a^2+B^2)>R>1.
for aa,bb in [(m('.25'),m('.25')),(m('.25'),m('-.25'))]:
    al=m(10)
    def test(q,u):
        def F(w):
            return (w-2*al)/(w+2*al)
        Z=F(q*(1j*aa-bb))
        T=Z.conjugate()
        Y=F(-q/u)
        # Keep the actual twisted matter factor, including non-unit |Z|.
        cos=Z.real/abs(Z)
        Q=m('.3')
        ratio=(5-3*cos)/8*((1-cos)/2)**(-Q/2)
        return ratio*2j/(Z-T)*(-Z*T/(4*Y)+(Z+T)/8)
    r=m('1.2')
    assert r>1 and r*r*(aa**2+bb**2)<1 and abs(bb*r)<1
    h=m('1e-9')
    def average(R):
        return mp.fsum(test(h,R*mp.expjpi(2*m(j)/80)) for j in range(80))/80
    aim=bb/(4*aa)
    for val in [average(r),(test(h,r)+test(h,-r))/2]:
        assert abs(val-aim)<h
    # Wrong side of the pole. The common matter factor changes only O(q).
    assert abs(average(h/(6*al))+al/(2*aa*h)+aim)<h
print('Two real boundary insertions and both contour windings pass')

# Integrate the Q derivative by parts. Only the lower end diverges.
# Adding the FP counterterm 1/(1-cos t) leaves a regular integrand.
x=s.symbols('x',positive=True)
P=(3-5*s.cos(x))/s.sin(x)
d=(1+s.cos(x)-s.log((1-s.cos(x))/2))/2
assert s.trigsimp(P.diff(x)-(5-3*s.cos(x))/s.sin(x)**2)==0
expr=-P*d.diff(x)+1/(1-s.cos(x))
reg=4-5*s.cos(x)/2
assert s.cancel(expr-reg)==0
Ip=s.integrate(reg,(x,0,s.pi))
assert Ip==4*s.pi
# Check the finite part directly including the lower logarithmic divergence.
cut=m('1e-15')
D=lambda t:(5-3*mp.cos(t))*(mp.cos(t/2)**2-mp.log(mp.sin(t/2)))/mp.sin(t)**2
direct=mp.quad(D,[cut,m('1e-6'),m('.01'),1,mp.pi])+2*mp.log(cut/2)/cut
assert abs(direct-4*mp.pi)<m('1e-12')
slope=(Ip/8)/(-2*s.pi)*(-s.pi**2/2)/s.pi**3 # alpha'=k_m^2=1
assert slope==1/(8*s.pi)
print('Angular derivative FP',mp.nstr(direct,14),'normalised slope',slope)

# Independent radial quadratures: set epsilon=1 in the rescaled integrals.
Jr=lambda n:mp.quad(lambda x:x**n*mp.exp(-x*x),[0,1,mp.inf])
scale=4*mp.pi**m('1.5')
dI=-4*mp.quad(lambda x:mp.log(x)/(1-x*x),[0,1])
e0=2*scale*Jr(3)/Jr(2)
e1=scale*Jr(5)/Jr(4)
L0=-mp.pi**2/scale*Jr(1)/Jr(2)
Q1=-mp.pi**2/scale*Jr(3)/Jr(4)
merged=6*dI/scale*Jr(3)/Jr(4)
for v,target in [(L0,-m('.5')),(Q1,-m(1)/3),(merged,1),(2/e0,1/(8*mp.pi)),((2-Q1-merged)/e1,1/(8*mp.pi))]:
    assert abs(v-target)<m('1e-35')
print('Protected slopes independently inferred',mp.nstr(2/e0),mp.nstr((2-Q1-merged)/e1))

# Direct fermion Wick signs for each member of the common transverse screen.
v=s.eye(10)
k=v[:,0]+s.I*v[:,4]
R=s.diag(*([1]*4+[-1]*6))
current=s.zeros(10,1)
for j in [1,2,3,5,6,7,8,9]:
    e=v[:,j]
    assert (k.T*e)[0]==(k.T*R*e)[0]==0
    # Contractions (14)(23) and (13)(24).
    current+=(e.T*R*e)[0]*(k-R*k)/2
assert current[:4,:]==s.zeros(4,1) and current[4,0]==-2*s.I
# RR chirality traces need rank zero or ten, forbidden for a single D3 open.
ranks={len({i}^{0,1,2,3}^{j}) for i in range(10) for j in range(10)}
assert ranks=={2,4,6}
# Spin(10) chiral weights and D3 reflection eigenspaces.
from itertools import product
eigs=[-w[0]*w[1] for w in product([1,-1],repeat=5) if s.prod(w)==1]
assert [eigs.count(i) for i in [1,-1]]==[8,8]
print('Tangential current zero. Transverse component',current[4,0], 'RR ranks',sorted(ranks),'spin rank 8+8')
