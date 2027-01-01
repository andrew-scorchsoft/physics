"""Actual lowest Siegel RR PCO tower powers, retained BRST algebra, RR spectator
rational pole, Clifford projectors and fixed-M ground seam. No full amplitude."""
import sympy as s
import numpy as np
from itertools import product

# PCO OPE power on c*xi derivative tower (picture -3/2-n).
for n in range(1,101):
    matter=(s.Rational(3,2)+n)-s.Rational(3,2)
    gamma_1=(3+2*n)-1-(n+2) # e^{2phi}, b*c, parti eta*highest derivative xi
    gamma_2=(3+2*n)-1-(n+1)-1 # total derivative
    assert matter==gamma_1==gamma_2==n>0
# c∂c ∂xi ghost branch: explicit contractions b∂c, anticommute eta past c.
b_cprime=-1 # graded b acting on ordered c∂c
eta_past_c=-1
partial_eta_partial_xi=-2
eta_partial_xi=1
first=-s.Rational(1,4)*b_cprime*eta_past_c*partial_eta_partial_xi
second=-s.Rational(1,4)*b_cprime*eta_past_c*eta_partial_xi
assert first==s.Rational(1,2) and second==-s.Rational(1,4)
assert first+second==s.Rational(1,4)
assert -s.Rational(1,4)*b_cprime*eta_past_c==-s.Rational(1,4)
# ground semirelative BRST; only c0+ coefficients produce c0+-free image.
b,bb=s.symbols("b bb")
Q=lambda f:-(s.diff(f,b,2)+s.diff(f,bb,2))
assert Q(b)==Q(bb)==0 and Q(b*b/2)==-1

# Spectator coordinate cancellation and relative collar primitive.
a,u,lam=s.symbols('a u lam',positive=True)
x,y,p,pp=s.symbols('x y p pp')
# Pairwise exponents after adding phi, spin, eta-xi and ∂X factors.
# keys ordered consistently; signs/overall cocycles stripped.
pairs=[(x,y),(p,pp),(p,x),(p,y),(pp,x),(pp,y)]
phi=[-s.Rational(1,4),2,s.Rational(1,2),s.Rational(1,2),-1,-1]
eta=[0,-2,0,0,0,0]
spin=[-s.Rational(3,4),0,-s.Rational(1,2),-s.Rational(1,2),0,0]
dX=[1,0,-1,-1,0,0]
powers=[sum(z) for z in zip(phi,eta,spin,dX)]
assert powers==[0,0,-1,-1,-1,-1]
kern=s.simplify(4*a*(a*a-u*u)*s.prod((z-w)**n for (z,w),n in zip(pairs,powers)).subs(
    {x:s.I*a,y:-s.I*a,p:s.I*u,pp:-s.I*u}))
assert kern==4*a/(a*a-u*u)
base=kern/4
u_lam=a*(1-lam)/(1+lam)
assert s.simplify(base.subs(u,u_lam)*s.diff(u_lam,lam)+1/(2*lam))==0
assert s.simplify(s.diff(s.atanh(u/a),u)-base)==0

# Explicit Euclidean 10D Clifford algebra (32x32), chiral trace and rank-one reflection.
I=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]],complex)
Z=np.diag([1,-1]).astype(complex)
def kron_all(items):
    out=items[0]
    for x in items[1:]:out=np.kron(out,x)
    return out
G=[]
for i in range(5):
    for P in [X,Y]:
        G.append(kron_all([Z]*i+[P]+[I]*(4-i)))
eye=np.eye(32,dtype=complex)
chir=(1j)**5*eye
for g in G:chir=chir@g
assert np.max(np.abs(chir@chir-eye))<1e-13
for Pch in [(eye+chir)/2,(eye-chir)/2]:
    for k in [np.array([0,0,0,0,1,2,3,0,-1,1]),np.array([0,0,0,0,-2,0,3,4,1,5])]:
        slk=sum(ki*g for ki,g in zip(k,G))
        k2=k@k
        M3=G[0]@G[1]@G[2]@G[3]
        for i,g in enumerate(G):
            assert abs(np.trace(Pch@g@slk)-16*k[i])<1e-12
            assert abs(np.trace(Pch@g@M3@slk))<1e-12
        assert abs(np.trace(Pch@slk@slk)-16*k2)<1e-12
        assert abs(np.trace(Pch@slk@M3@slk))<1e-12
        v=np.arange(10)-3
        slv=sum(vi*g for vi,g in zip(v,G))
        expected=sum(vi*g for vi,g in zip(2*k*(k@v)/k2-v,G))
        assert np.max(np.abs(slk@slv@slk/k2-expected))<1e-12
        assert np.max(np.abs(slk@slk-k2*eye))<1e-12

# Independent reduced scalar/free action, fixed M scale and moving-cut marker.
ML=s.Matrix([[1,-1],[-1,0]])
MT=s.Matrix([[-1,-1],[-1,0]])
assert ML.inv()==s.Matrix([[0,-1],[-1,-1]]) and MT.inv()==s.Matrix([[0,-1],[-1,1]])
Phi,k2,L,M,C=s.symbols('Phi k2 L M C',positive=True)
alpha=s.exp(-Phi/2)/M**2
L0=alpha*k2/2
GG=alpha*C
bare=s.simplify(GG/L0)
assert s.diff(bare,Phi)==0
long=s.exp(-L*L0)*bare
short=(1-s.exp(-L*L0))*bare
assert s.simplify(s.diff(long,Phi)-L*GG*s.exp(-L*L0)/2)==0
assert s.simplify(s.diff(long+short,Phi))==0
print("RR tower, c0 ghost branches, semirelative classes, actual spectator kernel, Clifford, free action and fixed-M cutoff checks PASS")
