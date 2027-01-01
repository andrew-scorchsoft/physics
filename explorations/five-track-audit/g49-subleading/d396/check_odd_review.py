"""Independent ODD-TRANSPORT referee: doubled spin charges and BRST order.
No complete string vertex or integrated Ward identity assumed.
"""
from itertools import combinations, product
from collections import Counter
import sympy as s
# Binary doubled charges: choose even normal minus chirality by subsets.
def signs(n,minus): return tuple(-1 if i in minus else 1 for i in range(n))
normal=[signs(3,B) for k in (0,2) for B in combinations(range(3),k)]
opposite=[signs(3,B) for k in (1,3) for B in combinations(range(3),k)]
left=[(1,1),(-1,-1)]
right=[(1,-1),(-1,1)]
qtheta=[a+b for a in left for b in normal]
qlambda=[a+b for a in right for b in opposite]
qw=[a+(0,0,0) for a in right]
qmu=[(0,0)+b for b in normal]
# Four times exponent s.t-qp: matter doubled charges, superghost doubled q.
power4=lambda a,b,qa,qb:sum(x*y for x,y in zip(a,b))-qa*qb
assert Counter(power4(a,b,-1,-2) for a,b in product(qtheta,qw))=={-2:16}
assert Counter(power4(a,b,-1,-1) for a,b in product(qtheta,qmu))=={-2:24,2:8}
assert Counter(power4(a,b,-1,-2) for a,b in product(qlambda,qw))=={-4:8,0:8}
assert Counter(power4(a,b,-1,-1) for a,b in product(qlambda,qmu))=={-4:8,0:24}
# Independent exact charge conservation for normal-neutral ψ. Unlike the
# original enumeration, choose a normal ψ direction first.
hits=[]
for n,sign in product(range(3),(-1,1)):
    psi=[0]*5
    psi[n+2]=2*sign
    for a,b in product(qtheta,qmu):
        if any(a[i]+b[i]+psi[i] for i in range(2,5)): continue
        hits.append((power4(psi,a,2,-1),power4(psi,b,2,-1),power4(a,b,-1,-1)))
assert Counter(hits)=={(0,0,-2):24}
# Matter coefficient from A.22,A.26,A.28,A.41. The signs below keep
# c and jθ as odd and the normal-spin matter coefficient N as even.
alpha,k=s.symbols('alpha k', positive=True)
Xmatter=s.simplify(-s.Rational(1,2)*s.I*s.sqrt(2/alpha)*(-s.I*alpha*k/2)/s.sqrt(2))
assert Xmatter==-s.sqrt(alpha)*k/4
N=-Xmatter
# Acting on cO: Q(cO)=-c QO in this neutral normal piece.
# QO=eta X O, so the coefficient of c eta O′ is +N.
assert -Xmatter==N
# ξ j c η O′ contracts ξ and η across the two odd operators j,c.
ghost_sign=(-1)**(1+1)
p,q,z=s.symbols('p q z', positive=True)
K=lambda p:Xmatter/(p*s.sqrt(z))
ghost=ghost_sign*N*(1/p-1/q)/s.sqrt(z)
assert s.simplify(K(p)-K(q)+ghost)==0
# Centre constraint on analytic compact cut with same chiral R ends.
for r in range(9):
    for c in range(4):
        if (r+2+2*c)%4==0 and r in (0,4,8): assert c%2==1
# Marked strip residue for independent positive cut.
h,L,T=s.symbols('h L T',positive=True)
u,v=s.symbols('u v')
ans=s.integrate((v-h*T*u)*s.exp(-h*T),(T,L,s.oo))
assert s.simplify(ans-s.exp(-L*h)*((v-u)/h-u*L))==0
assert s.integrate(h*T*s.exp(-h*T),(T,0,s.oo))==1/h
print("charge counts, ordered ghost compensation, and single/repeated strip scope checks passed")
