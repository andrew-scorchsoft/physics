"""Exact graph/Grassmann checks and finite-torus contact diagnostic.
Only restricted cuts/model, not physical string result.
"""
from itertools import combinations, product
import sympy as s
import mpmath as m

# Connected labelled multigraphs, count edges 6D-leading valences, one-particle-irreducible.
def graphs(valences,L,E=4):
    V=len(valences); I=V+L-1
    pairs=list(combinations(range(V),2))+[(i,i) for i in range(V)]
    out=set()
    for ns in product(range(I+1),repeat=len(pairs)):
        if sum(ns)!=I: continue
        d=[0]*V; edges=[]
        for (i,j),n in zip(pairs,ns):
            d[i]+=n; d[j]+=n; edges += [(i,j)]*n
        ext=[v-x for v,x in zip(valences,d)]
        if sum(ext)!=E or min(ext)<0: continue
        def conn(ed):
            u={0}
            while True:
                v=u|{j for i,j in ed if i in u}|{i for i,j in ed if j in u}
                if v==u:return len(u)==V
                u=v
        if not conn(edges) or any(not conn(edges[:i]+edges[i+1:]) for i in range(I)):continue
        # distinct labelled classes under permutations preserving valences
        from itertools import permutations
        forms=[]
        for p in permutations(range(V)):
            if tuple(valences[j] for j in p)!=tuple(valences):continue
            inv={j:i for i,j in enumerate(p)}
            forms.append((tuple(ext[j] for j in p),tuple(sorted(tuple(sorted((inv[i],inv[j]))) for i,j in edges))))
        out.add(min(forms))
    return sorted(out)

for vals in ((4,4,4),(6,4),(8,)):
    gg=graphs(vals,2); print('valences',vals,'1PI classes',len(gg))
    for e,edges in gg: print('  external',e,'edges',edges)
no_self=[(e,ed) for e,ed in graphs((4,4,4),2) if all(i != j for i,j in ed)]
assert {tuple(sorted(x[0])) for x in no_self} == {(0,2,2),(1,1,2)}
assert len(no_self)==2
assert [(e,ed) for e,ed in graphs((6,4),2) if all(i!=j for i,j in ed)] == [((3,1),((0,1),(0,1),(0,1)))]

# One R-index gluing delta^4 in 6d: internal four Grassmann coordinates
# [λ_a, λ_b], independent external Grassmann Q_left, Q_right.
# Exact coefficient for every external subset in product delta^4(Q_L+Mη) delta^4(Q_R−Mη).
M=s.Matrix([[1,2,3,4],[2,1,0,-1],[1,0,3,2],[0,1,2,1]])
assert M.det()!=0

def mul(a,b):
    c={}
    for i,x in a.items():
        for j,y in b.items():
            if i&j: continue
            inv=sum((i>>(k+1)).bit_count() for k in range(12) if (j>>k)&1)
            z=i|j; c[z]=c.get(z,0)+(-1 if inv%2 else 1)*x*y
    return {i:v for i,v in c.items() if v}
left={0:1};right={0:1};tot={0:1}
for a in range(4):
    l={1<<a:1};r={1<<(a+4):1}
    for j in range(4):
        l[1<<(8+j)]=M[a,j];r[1<<(8+j)]=-M[a,j]
    left=mul(left,l);right=mul(right,r)
    tot=mul(tot,{1<<a:1,1<<(a+4):1})
full=mul(left,right)
out={k&255:v for k,v in full.items() if (k>>8)==15}
assert out == {k:M.det()*v for k,v in tot.items()}
# Pf(P)=det M Pf(J⊕J) = det M, i.e. (up to convention) six-dimensional invariant P².
J=s.Matrix([[0,1],[-1,0]]); P=M*s.diag(J,J)*M.T
pf=lambda A: A[0,1]*A[2,3]-A[0,2]*A[1,3]+A[0,3]*A[1,2]
assert pf(P)==M.det();print('Grassmann gluing (all 16 components) det and Pf verified.')

# External p^4 kinematic tree prefactor times quartic cuts.
# k_i=ε k'_i, a fixed hard six-dim null cut loop, s=ε²S; t=-2ε k3'·a.
e,S,T,q=s.symbols('eps S T q');
chain=e**4*(e**2*S)**4; triangle=e**4*(e**2*S)**2*(e*T)**2
contact=e**4*(e**2*S)**2*4*q**4
assert [s.degree(expr,e) for expr in (chain,triangle,contact)] == [12,10,8]
print('two quartic maximal cut hard exponents 12,10; massive local subvertex diagnostic 8.')

# Epstein zeta coefficient formal contact example. E_un(s)=Σ′ y^s/|m−nτ|^(2s).
# Completed E^*=π^(−s)Γ(s) E_un(s); E^*(s)=E^*(1−s).
# At s=-2, E'_un(-2)=4/π^5 E_un(3), ζ'_M(-2)=64/(πv²) E_un(3).
# Positive Fourier mode of E_un(3) exact half-integral Bessel polynomial:
m.mp.dps=40
for k in range(1,6):
    sig=sum(m.mpf(d)**-5 for d in range(1,k+1) if k%d==0)
    for y in [m.mpf(1),m.mpf(3),m.mpf(10)]:
        z=2*m.pi*k*y
        coeff=4*m.pi**3/m.gamma(3)*m.sqrt(y)*k**m.mpf('2.5')*sig*m.besselk(m.mpf('2.5'),z)
        expected=m.pi**3*k*k*sig*m.exp(-z)*(1+3/z+3/z**2)
        assert m.almosteq(coeff,expected)
print('E_un(3) nonzero charge coefficient and integer-power Bessel asymptotic verified.')
# At a physical massive two-particle threshold the scalar bubble finite part
# is locally integrable, even if the cut masses are collinear KK vectors.
for A,B in [(m.mpf(2),m.mpf(3)),(m.mpf(1),m.mpf(1)),(m.mpf(2),m.mpf(0))]:
    f=lambda t: 2*m.log(abs(t*A-(1-t)*B))
    z=B/(A+B); intervals=[0,z,1] if z else [0,1]
    # mpmath sometimes samples the exact root on subdivision; integrate each side
    # after x→u and use analytic antiderivative at endpoint as independent check.
    def piece(c):
        return m.quad(lambda u: 2*m.log(u),[0,c]) if c>0 else m.mpf(0)
    result=(piece(A)+piece(B))/(A+B)
    alog=lambda c:c*m.log(c) if c else m.mpf(0)
    exact=2*(alog(A)+alog(B)-A-B)/(A+B)
    assert m.almosteq(result,exact)
print('massive/one-massless threshold log integrability checked.')
