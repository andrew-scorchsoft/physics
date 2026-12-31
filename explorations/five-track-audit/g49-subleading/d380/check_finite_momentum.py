"""D380 genuine cylinder image and theta network finite-KN tests."""
import mpmath as mp
import numpy as np
import sympy as sp

mp.mp.dps = 40
# t = exp(-2 pi d). Both signs of d and both equal/opposite side pairs.
j1=(2/mp.pi)*mp.quad(lambda t:(-mp.log1p(-t)+mp.log1p(t))/t,[0,1])
j2=(1/mp.pi)*mp.quad(lambda t:(mp.log1p(-t)**2-mp.log1p(t)**2)/t,[0,1])
assert abs(j1-mp.pi/2)<mp.mpf('1e-36')
assert abs(j2-7*mp.zeta(3)/(4*mp.pi))<mp.mpf('1e-32')
def J(z):
    return (2/mp.pi)*mp.quad(lambda t: ((1-t)**(-z)-(1+t)**(-z))/t,[0,1])
z=mp.mpf('0.001')
assert abs((J(z)-j1*z)/z**2-j2)<mp.mpf('.004')
# Actual signed Green moment physical covariance = 2 alpha' b;
# orientation signs include 2 equal and 2 opposite, and both d signs.
assert abs(2*j1-mp.pi)<mp.mpf('1e-36')
firstmoment=8*mp.quad(lambda d:d*(-mp.log(-mp.expm1(-2*mp.pi*d))+mp.log1p(mp.exp(-2*mp.pi*d))),[0,1,mp.inf])
assert abs(firstmoment-7*mp.zeta(3)/(2*mp.pi**2))<mp.mpf('1e-32')
print('J1, J2, finite-interval deficit / alpha-prime:',float(j1),float(j2),float(firstmoment))

# Exact resistor network independent of cycle formula: subdivide edges.
C=np.array([[1.,0.],[0.,1.],[-1.,-1.]])
def network_resistance(t,e,x,f,y):
    points={j:[] for j in range(3)}
    points[e].append((x,2)); points[f].append((y,3))
    G=np.zeros((4,4))
    for j in range(3):
        pts=[(0.,0)]+sorted(points[j])+[(t[j],1)]
        for (a,u),(b,v) in zip(pts,pts[1:]):
            assert b>a
            g=1/(b-a)
            G[u,u]+=g; G[v,v]+=g; G[u,v]-=g; G[v,u]-=g
    cur=np.array([0.,0.,1.,-1.])
    return cur@np.linalg.pinv(G)@cur
def cycle_resistance(t,e,x,f,y):
    Y=C.T@np.diag(t)@C
    if e==f:
        L=abs(x-y)
    else:
        L=x+y
    w=x*C[e]-y*C[f]
    return L-w@np.linalg.solve(Y,w)
for t in [np.array([1.,2.,3.]), np.array([.2,3.,11.]), np.array([1.4,1.8,2.6])]:
    for e in range(3):
        for f in range(3):
            x=.19*t[e];y=.73*t[f]
            assert abs(network_resistance(t,e,x,f,y)-cycle_resistance(t,e,x,f,y))<2e-12
print('actual theta resistance verified independently in 27 split resistor networks')

# Odd cap [1,1] and free pair: exact graph three-point channels.
x,T,c=sp.symbols('x T c',positive=True)
rA=x-c*x**2;rB=T-x-c*(T-x)**2;rAB=T-c*T**2
assert sp.simplify((rA+rB-rAB)/2-x*(T-x)*c)==0
# For x<=T/2, exponential bounded by exp(-S*x*T*c/2),
# hence two endpoints integrate at most 4/(S*T*c), also T.
for t in [np.array([10.,20.,30.]),np.array([100.,100.,100.])]:
    Y=C.T@np.diag(t)@C
    for e in range(3):
        c=float(C[e]@np.linalg.solve(Y,C[e]))
        T=float(t[e])
        for S in [1e-3,.1,1,10]:
            actual=mp.quad(lambda x:mp.exp(-S*c*x*(T-x)),[0,T/2,T])
            assert actual<=min(T,4/(S*T*c))+1e-9
# actual cap-cap cross term joint double variation across different edges:
# R(x,y)=x+y-(xCe-yCf)^T Y^-1(xCe-yCf)
a,b,r,v=sp.symbols('a b r v')
cross=lambda x,y: x+y-a*x*x-b*y*y+2*r*x*y
assert sp.expand(cross(x,v)-cross(0,v)-cross(x,0)+cross(0,0))==2*r*x*v
# For opposite caps one coordinate is T-y; mixed derivative flips sign.
assert sp.expand(cross(x,T-v)-cross(0,T-v)-cross(x,T)+cross(0,T))==-2*r*x*v
print('odd-cap graph exponent and exact mixed cap finite difference checked')

# Finite offset artifact: identical fixed Taylor coefficient, different
# smooth KN remainder; exact radial integration for any positive graph r.
S,r,d=sp.symbols('S r d',positive=True)
exact=(1-sp.exp(-S*d))/(S*r)
assert sp.limit(exact,S,0,dir='+')==d/r
# Concrete edge-e=0,f=1, shape lengths (1,1,1), x,y centres (1/2,1/2).
r0=cycle_resistance(np.ones(3),0,.5,1,.5)
assert abs(r0-.5)<1e-12
for S in [0.2,.05,.01,.001]:
    val=-mp.expm1(-S/3)/(S*r0)
    assert abs(val-2/3)<S/8
print('constant KN shift delta=1/3 at symmetric theta centre leaves endpoint',2/3)

# Cross-coupling DtN block for one transverse Neumann Fourier mode.
# J reflection sign (-1)^n; zero mode matrix invariant.
for L in [2.,5.,10.]:
    for n in range(1,5):
        z=2*n*mp.pi; A=z/mp.tanh(z*L); B=z/mp.sinh(z*L)
        M=mp.matrix([[A,-B],[-B,A]]);Jr=mp.diag([1,(-1)**n])
        delta=Jr*M*Jr-M
        assert abs(delta[0,1]) <= 4*z*mp.exp(-z*L)/(1-mp.exp(-2*z*L))+mp.mpf('1e-35')
print('reflection changes only exponentially small transverse DtN coupling')
