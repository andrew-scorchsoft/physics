"""D375 after D377. Actual mixed EOM, moving split and lower Ward dimensions."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import prod
import sympy as s

# Torus coefficient of the trace of a permutation via Jacobi-Trudi.
def character(highest,weight,cycles):
    shift=-min(highest)
    part=[i+shift for i in highest if i+shift]
    sizes=cycles+(1,1)
    target=(2+shift,)*len(cycles)+tuple(x+shift for x in weight[-2:])
    @lru_cache(None)
    def coefficient(ds,counts):
        if len(ds)==1:
            return int(ds[0]==sum(a*b for a,b in zip(counts,sizes)))
        return sum(coefficient(ds[1:],tuple(a-b for a,b in zip(counts,c)))
                   for c in product(*(range(1+min(a,ds[0]//b)) for a,b in zip(counts,sizes)))
                   if sum(a*b for a,b in zip(c,sizes))==ds[0])
    out=0
    for p in permutations(range(len(part))):
        ds=sorted(d-i+j for i,(d,j) in enumerate(zip(part,p)))
        if min(ds)<0: continue
        odd=sum(p[i]>p[j] for i,j in combinations(range(len(part)),2))
        out+=(-1)**odd*coefficient(tuple(ds),target)
    assert sum(weight)==sum(highest)
    return out*(-1)**(shift*(sum(cycles)-len(cycles)))
for highest in [(3,3,3,0,0),(4,4,3,-1,-1)]:
    chars=[character(highest,(2,2,2,3,0),c) for c in [(1,1,1),(2,1),(3,)]]
    assert chars==([1,-1,1] if highest[0]==3 else [8,0,-1])
    print('five legs',highest,chars,F(chars[0]+3*chars[1]+2*chars[2],6))
assert [1,1]==[character((4,4,0,0),(2,2,4,0),c) for c in [(1,1),(2,)]]
# Normalised rows with h insertion: division by sqrt(a) m_n.
def diff(v): return v[0]-2*v[1]+v[2]
parts=[[F(f,1+n) for n in range(3)] for f in [12,24,-24]]
parts+=[[F(12*n,n+1) for n in range(3)],[-12]*3]
assert all(sum(p)==0 for p in zip(*parts))
assert list(map(diff,parts))==[4,8,-8,-4,0]
assert [14+4*n-6-4*(n+2) for n in range(3)]==[0]*3
# Tilted Y and Z after multiplication by r. Evaluate full profile by beta moments.
def moment(i,n): return prod(F(3+j,n+5+j) for j in range(i))
def row(n):
    # x=Z/Y, u=Z/(Y+Z), A=1-u. S=Y+Z independent, mean n+5.
    return (6+2*n)*moment(1,n)-(n+5)*(2*moment(1,n)-moment(2,n))+moment(2,n)
assert all(row(n)==0 for n in range(3))
assert diff([-moment(2,n) for n in range(3)])==-F(3,70)
Q,L,c=s.symbols("Q L c",positive=True)
Qp=Q+c*Q**2
for sign in [1,-1]:
    part=(s.exp(-L*Qp) if sign==1 else 1-s.exp(-L*Qp))
    assert s.simplify(s.diff((1+c*Q)*part/Qp,c).subs(c,0)+sign*L*Q*s.exp(-L*Q))==0
assert s.integrate((Q-L)/Q**3,(Q,L,s.oo))==1/(2*L)
print('All zero-mode scores, moving split and heat derivatives OK.')
assert [character((4,4,0,0),(2,2,3,1),c) for c in [(1,1),(2,)]]==[2,0]
# Four hard massless legs in angle basis a,b. Square a,b by conservation.
A,B,C,D,X,Y,U,V,m,n=s.symbols('A B C D X Y U V m n')
i,j,a,b,d=(A,B),(C,D),(1,0),(0,1),(m,n)
I,J=(X,Y),(U,V)
P,R=((-A*X-C*U,-A*Y-C*V),(-B*X-D*U,-B*Y-D*V))
def br(u,v): return u[0]*v[1]-u[1]*v[0]
f40=br(i,j)**4*br(I,P)**2*br(J,P)**2
f31=br(i,j)**4*br(I,P)*br(J,P)*(br(I,P)*br(J,R)+br(I,R)*br(J,P))
val=br(i,j)*br(P,R)**3*br(I,J)*br(i,b)*br(j,b)*(br(i,d)*br(j,b)+br(j,d)*br(i,b))
target=2*br(d,a)*f40+br(d,b)*f31
print('sign of alternating convention',s.factor(val/target))
assert s.factor(val/target)==-1
fixture={A:3,B:1,C:-1,D:4,X:-1,Y:2,U:3,V:-2}
assert (f40.subs(fixture),f31.subs(fixture))==(65804544,-241283328)
print("Direct lower-four condition and symbolic soft identity OK")
