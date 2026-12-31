"""Independent toy check of graded forward homotopy/trace theorem.

Finite Clifford modules (1,2 complex modes), exact symbolic soft scale.
Tests all algebraic identities on basis matrices; no physical identification.
"""
import sympy as sp
from collections import defaultdict
from itertools import product
T=sp.symbols('T',real=True)

def grade(n): return n.bit_count()&1
def clean(d): return {k:sp.expand(v) for k,v in d.items() if sp.expand(v)!=0}
def add(A,B,fac=1):
    out=defaultdict(lambda:sp.S.Zero,A)
    for k,v in B.items():out[k]+=fac*v
    return clean(out)
def scale(A,c):return clean({k:c*v for k,v in A.items()})
def action(index,i):
    mode,create=divmod(index,2)
    bit=1<<mode
    if bool(i&bit)==bool(create):return None
    return i^bit,(-1)**grade(i&(bit-1))
def L(A,q):
    out=defaultdict(lambda:sp.S.Zero)
    for (mask,i,j),v in A.items():
        a=action(q,i)
        if a:out[mask,a[0],j]+=(-1)**grade(mask)*a[1]*v
    return clean(out)
def adj(A,q):
    out=defaultdict(lambda:sp.S.Zero)
    for (mask,i,j),v in A.items():
        a=action(q,i)
        if a:out[mask,a[0],j]+=(-1)**grade(mask)*a[1]*v
        mode=q//2
        k=j^(1<<mode)
        a=action(q,k)
        if a and a[0]==j:
            out[mask,i,k]-=(-1)**(grade(mask)+grade(i)+grade(j))*a[1]*v
    return clean(out)
def ext(A,q):
    out=defaultdict(lambda:sp.S.Zero)
    bit=1<<q
    for (mask,i,j),v in A.items():
        if mask&bit==0:
            out[mask|bit,i,j]+=T*(-1)**grade(mask&(bit-1))*v
    return clean(out)
def Q(A,q):return add(ext(A,q),adj(A,q))
def H(A,q):return L(A,q^1)
def tr(A,weighted=None):
    out=defaultdict(lambda:sp.S.Zero)
    for (mask,i,j),v in A.items():
        if i==j:out[mask]+=(-1)**grade(i)*v*(weighted(i) if weighted else 1)
    return clean(out)

for n in [1,2]:
    dim=1<<n; count=2*n
    # Complete basis test at external mask zero, all internal matrix units.
    # Algebra extends to other masks by standard graded tensor product;
    # verify selected nonzero masks too.
    for mask in [0,1,(1<<count)-1]:
        for i,j in product(range(dim),repeat=2):
            A={(mask,i,j):sp.S.One}
            for a,b in product(range(count),repeat=2):
                assert add(Q(Q(A,b),a),Q(Q(A,a),b))=={}
                assert add(Q(H(A,b),a),H(Q(A,a),b))==(A if a==b else {})
            for a in range(count):
                assert tr(adj(A,a))=={}
    # Construct invariant with one nonzero constant scalar seed.
    B={(0,0,0):sp.S.One}
    A=B
    for i in range(count-1,-1,-1):A=Q(A,i)
    assert all(Q(A,i)=={} for i in range(count))
    assert tr(A)=={(1<<count)-1:T**count}
    # Homotopy seed actual product H_last..H_first A.
    Bactual=A
    for i in range(count):Bactual=H(Bactual,i)
    Arec=Bactual
    for i in range(count-1,-1,-1):Arec=Q(Arec,i)
    assert Arec==A
    # Constant invariant from full internal adjoints of vacuum seed
    # invalidates homogeneous scalar shift: its zero-soft term is identity
    # up to basis orientation, has zero supertrace but nonzero weighted trace.
    A0=clean({k:v.subs(T,0) for k,v in A.items()})
    assert A0
    assert tr(A0)=={}
    assert tr(A0,lambda i:1 if i==0 else 0)
    # Make whole response soft on every component. Actual homotopy seed stays
    # soft and complete graded trace has an additional soft power.
    Asoft=scale(A,T)
    assert tr(Asoft)=={(1<<count)-1:T**(count+1)}
    assert all(v.subs(T,0)==0 for v in Asoft.values())
    print(f'{n} complex Clifford modes: complete homotopy/trace algebra passes; incomplete weighted trace gives a nonzero soft^0 term.')

# Nonuniform gap counterexample: scale internal q to g*q, so C~g^2;
# fixed gap g>0 implies homotopy H scales as 1/g.
g=sp.symbols('g',positive=True)
count=4
B={(0,0,0):T/g}
Ag=B
for i in range(count-1,-1,-1):
    Ag=add(ext(Ag,i),scale(adj(Ag,i),g))
assert all(v.subs(T,0)==0 for v in Ag.values())
assert tr(Ag)=={15:T**5/g}
assert tr(Ag)[15].subs(g,T)==T**4
print('Nonuniform gap toy: fixed-g soft^5 trace becomes soft^4 on g=soft path.')
