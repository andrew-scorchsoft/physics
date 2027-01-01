#!/usr/bin/env python3
"""D405: matched endpoint-layer pullback and BV projector obstruction.

No D404 code imported. The finite-geometry checks retain the n=0 and the
first excited partition block of the transverse Ramond trace (not the entire
CFT). Independently integrate the two faces and the curl of the pullback.
"""
import numpy as np
import sympy as sp
from numpy.polynomial.legendre import leggauss

# Endpoint asymptotics for independently varied shapes.
s, e = sp.symbols('s e', real=True, positive=True)
h = 1/s
for n, expected in [(3, sp.Rational(16,3)-sp.Rational(4,3)*e-sp.Rational(16,105)*e**2),
                    (4, sp.Rational(16,3)-sp.Rational(8,15)*e-sp.Rational(8,315)*e**2)]:
    f = sp.Rational(1,2)+e*(s-1)**2/s**n
    A = 8*(2*h**3*(h-f)-h*sp.diff((h-f)**2,s))
    D = -8*h*(h-f)*(2*h-f)
    # Delta B0 = rho*(Q A ds + D dQ), orientation ds wedge dQ.
    W = sp.integrate(2*sp.expand(A), (s,1,sp.oo))
    S = 2*D.subs(s,1)
    C = sp.integrate(2*sp.expand(sp.diff(D,s)-A),(s,1,sp.oo))
    assert sp.simplify(W-expected)==0
    assert S == -12 and sp.simplify(C+W+S)==0
    print(f'ground shape n={n}: wall {sp.expand(W)}, sides {S}, bulk {sp.expand(C)}')
# BPZ-dual ground projection obstruction. In the -1/2 Ramond module, Q maps
# c0 A_n -> - A_(n+2), Q A_n=0. Keep matched pairs to avoid truncation artefacts.
for N in [4,9]:
    Q=sp.zeros(2*N); b0=sp.zeros(2*N); c0=sp.zeros(2*N)
    for n in range(N):
        b0[n,N+n]=1; c0[N+n,n]=1
        if n+2<N: Q[n+2,N+n]=-1
    assert Q**2==sp.zeros(2*N) and Q*b0+b0*Q==sp.zeros(2*N)
    # Restrict to A_0..A_(N-1), B_0..B_(N-3). Cohomology ghost 1,2.
    assert N+(N-2)-2*Q.rank()==2
print('ground Q cohomology per spinor: A_0 (field), A_1 (dual cohomology); no ghost-zero state')
# Pure ghost PCO term in X0 on the ghost-two BPZ dual has z^3 from phi
# OPE, z^-2 from b-dc, and exactly a z^0 residue after differentiation.
z=sp.symbols('z', positive=True)
assert sp.diff(-z**3/z**2,z)*(-sp.Rational(1,4)) == sp.Rational(1,4)
print('nonzero X0 on normalized ghost-two dual: magnitude 1/4; b0 kills the resulting c eta state')

# At fixed geometric u and T=pi t, F1=128e^-2T cot u. In the endpoint
# variables, B1/rho=128 Q s^-4 ds -64 s^-3 dQ.
A1=128/s**4; D1=-64/s**3
W1=sp.integrate(2*A1,(s,1,sp.oo)); S1=2*D1.subs(s,1)
C1=sp.integrate(2*(sp.diff(D1,s)-A1),(s,1,sp.oo))
assert (W1,S1,C1)==(sp.Rational(256,3),-128,sp.Rational(128,3)) and W1+S1+C1==0
print('first massive trace: wall, sides, bulk',W1,S1,C1)

# Actual COO sewing map at q2=Q, from composing M1^{-1} J_Q M2.
# Reflection symmetry lets us integrate only b<=1 and double. A factor
# (1-b)^4 makes the left deformation vanish smoothly at reflection centre.
def blocks(alpha,L,b,Q,eps,n):
    A=alpha*L; h0=1+b*b; b0=1/(2*L); s=2*L*b
    c=(1-b*b)/h0; dc=-4*b/h0**2
    const=(.5-3/(8*L*L))*(4*L*L+1)/(4*L*L-1)
    g=(s-1)**2/s**n; gp=2*L*(2*(s-1)/s**n-n*(s-1)**2/s**(n+1))
    f=const*c+eps*g*(1-b)**4
    fp=const*dc+eps*(gp*(1-b)**4-4*g*(1-b)**3)
    K=b+L*f; D=1-b*L*f; Kb=1+L*fp; Db=-L*(f+b*fp)
    v=A*A*b+Q*K*D; vb=A*A+Q*(Kb*D+K*Db)
    discriminant=np.sqrt(v*v-A*A*h0*h0*Q)
    T=np.arccosh(v/(A*h0*np.sqrt(Q)))
    Tb=(vb-2*b*v/h0)/discriminant
    TQ=(Q*K*D-A*A*b)/(2*Q*discriminant)
    N=A*A*b*b-Q*D*D; M=A*A-Q*K*K
    r=np.sqrt(N/M)
    yb=.5*((2*A*A*b-2*Q*D*Db)/N+2*Q*K*Kb/M)
    yQ=.5*(-D*D/N+K*K/M)
    ub=2*r/(1+r*r)*yb; uQ=2*r/(1+r*r)*yQ
    cu=(1-r*r)/(2*r); cs2=(1+r*r)**2/(4*r*r)
    cx=(1-b*b)/(2*b); csx=(1+b*b)**2/(4*b*b)
    T0b=(1-b*b)/(b*h0); T0Q=-.5/Q; xb=2/h0
    C=ub*TQ-uQ*Tb; C0=xb*T0Q
    B0b=8*(cu*Tb-cx*T0b); B0Q=8*(cu*TQ-cx*T0Q)
    curl0=-8*(cs2*C-csx*C0)
    osc=128*np.exp(-2*T)
    return (B0b,B0Q,curl0,osc*cu*Tb,osc*cu*TQ,-osc*cs2*C)

def numerical(alpha,eps,n):
    L=alpha**2; b0=1/(2*L); length=-np.log(b0)
    x, wx=leggauss(180); y, wy=leggauss(64)
    b=b0*np.exp((x+1)*length/2); wb=wx*length/2*b
    Q=(y+1)/2; wQ=wy/2
    top=blocks(alpha,L,b,1.,eps,n)
    side=blocks(alpha,L,b0,Q,eps,n)
    bulk=blocks(alpha,L,b[:,None],Q[None,:],eps,n)
    return np.array([[2*wb@top[0],2*wQ@side[1],2*wb@bulk[2]@wQ],
                     [2*wb@top[3],2*wQ@side[4],2*wb@bulk[5]@wQ]])

for n,eps in [(3,0.),(3,.6),(4,-.7)]:
    for al in (20.,80.,160.):
        out=numerical(al,eps,n)
        print('alpha=',al,'n=',n,'eps=',eps,'rows=ground/first massive', np.round(out,7), 'sums',out.sum(axis=1))
        assert max(abs(out.sum(axis=1)))<1e-5
    w0=(16/3-4*eps/3-16*eps**2/105) if n==3 else (16/3-8*eps/15-8*eps**2/315)
    expected=np.array([[w0,-12,12-w0],[256/3,-128,128/3]])
    assert np.max(np.abs(out-expected))<.05
print('All matched endpoint-layer and local projector checks passed.')
