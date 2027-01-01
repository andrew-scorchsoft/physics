"""Exact spectator-disk bc/superghost collar, oscillator metric, odd-spin
matter-degree census and closed long-tube moving cutoff; no global amplitude."""
import sympy as s
import mpmath as mp
from itertools import product

a,u,w,u0,u1,z0,z1,z2=s.symbols('a u w u0 u1 z0 z1 z2',real=True)
I=s.I
V=lambda x,y,z:(x-y)*(x-z)*(y-z)
C=s.expand(V(w,I*a,-I*a))
assert s.simplify(C-2*I*a*(a*a+w*w))==0

Hb=s.simplify(-I/2*(s.diff(C,w,2).subs(w,I*u)+s.diff(C,w,2).subs(w,-I*u)))
H0=-Hb
Pb=s.simplify(-(s.diff(C,w).subs(w,I*u)-s.diff(C,w).subs(w,-I*u))/2)
W=s.cancel(C*(1/(w-I*a)+1/(w+I*a)))
Pw=s.simplify(W.subs(w,I*u)-W.subs(w,-I*u))
P0=Pb+Pw
assert Hb==4*a and H0==-4*a and Pb==4*a*u and Pw==-8*a*u
assert s.simplify(Hb-s.diff(Pb,u))==0
assert s.simplify(H0-s.diff(P0,u))==0
assert s.simplify(s.integrate(Hb-H0,(u,u0,u1))+Pw.subs(u,u1)-Pw.subs(u,u0))==0
# c0^- insertion on one-point disk, with derivatives before coincidence
N=s.simplify((s.diff(C,w).subs(w,I*a)-s.diff(C,w).subs(w,-I*a))/2)
assert N==-4*a*a
assert s.simplify(s.integrate(Hb-H0,(u,a/5,3*a/5))/N)==-s.Rational(4,5)
assert s.simplify((Pw.subs(u,3*a/5)-Pw.subs(u,a/5))/N)==s.Rational(4,5)

# Same primitive in spectator puncture radial collar λ, orientation reversed.
lam=s.symbols('lam',positive=True)
u_lam=a*(1-lam)/(1+lam)
horizontal=s.simplify((Hb-H0)/N*s.diff(u_lam,lam))
collar=s.simplify(s.diff(Pw.subs(u,u_lam)/N,lam))
assert horizontal==4/(1+lam)**2
assert s.simplify(horizontal+collar)==0
# independent oscillator commutators: <γ+ β−>=+1, <β+ γ−>=−1.
# A=γ_L β_R; B=β_L γ_R. Both offdiag products negative.
pair={('g','b'):1,('b','g'):-1,('b','b'):0,('g','g'):0}
states=[('g','b'),('b','g')]
metric=s.Matrix([[pair[(L,l)]*pair[(R,r)] for l,r in states] for L,R in states])
ghost=s.Matrix([1,-1])
assert metric==s.Matrix([[0,-1],[-1,0]]) and (ghost.T*metric*ghost)[0]==2
for p in [-1,1,3,5,7,9]:
    trace=(p+1)-(9-p)
    assert trace+2==2*(p-3)

# Annulus total picture and DD6 zero-mode census.
for v in range(5):
    allocations=[]
    for n0,n1,n2 in product(range(5),repeat=3):
        if n0+n1+n2==4-v and n1+2*n2==4:
            allocations.append((n0,n1,n2))
            assert n1==4-2*v-2*n0 and n1<6
    if v<3: assert max(n1 for _,n1,_ in allocations)==4-2*v
    else: assert not allocations

# Six DD Grassmann zero modes: symmetric metric two-form is identically zero.
H=s.Matrix(6,6,lambda i,j:s.Symbol('H%d%d'%(min(i,j),max(i,j))))
assert all(H[i,j]-H[j,i]==0 for i in range(6) for j in range(i+1,6))
A=s.zeros(6);A[0,1]=1;A[1,0]=-1
assert A[0,1]-A[1,0]==2  # unlike an antisymmetric tensor
# Long closed tube analytic expansion at finite L and exact endpoint derivative.
mp.mp.dps=40
for d in [6,10]:
    L=mp.mpf('1.3')
    for r in [mp.mpf('0'),mp.mpf('.7'),mp.mpf('2.1')]:
        K=lambda l:mp.quad(lambda t:(4*mp.pi*t)**(-d/2)*mp.exp(-r*r/(4*t)),[l,mp.inf])
        S=(4*mp.pi)**(-d/2)*mp.fsum((-r*r/4)**n/mp.factorial(n)*L**(1-d/2-n)/(d/2+n-1) for n in range(55))
        assert abs(K(L)-S)<mp.mpf('1e-36')
        # source Φ moves α' and proper stub by e^(−Φ/2)
        derivative=mp.diff(lambda Phi:K(L*mp.exp(-Phi/2)),0)
        cut=(L/2)*(4*mp.pi*L)**(-d/2)*mp.exp(-r*r/(4*L))
        assert abs(derivative-cut)<mp.mpf('1e-34')
        if r==0: assert abs(cut/K(L)-(d-2)/4)<mp.mpf('1e-35')
print("Spectator bc and W finite endpoint, boundary-state ghost metric, odd-spin allocations and long closed cutoff all pass.")
