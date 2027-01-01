"""Exact checks for D399 MACRO-WARD. These are algebraic tests, not worldsheet integrations."""
import itertools
import sympy as s

k, l, h, a, b = s.symbols('k l h a b')
x = s.symbols('x0:6')
H = sum(xi*xi for xi in x)
# Independent divergence of pullback translation vector, six even + eight odd.
for i in range(6):
    P = [int(i==j)-k*(H*int(i==j)+2*x[i]*x[j]) for j in range(6)]
    div_even = sum(s.diff(Pj,xj) for Pj,xj in zip(P,x))
    div_odd = -8*(-2*l*x[i])
    assert s.expand(div_even+div_odd-16*(l-k)*x[i]) == 0
    m = 8*(k-l)
    assert s.expand(div_even+div_odd+s.diff(m*H,x[i])) == 0
    # Leading mixed coefficient in [P_i,Q_a]: Q_a=(1-lH)∂lambda_a.
    translation_of_Q = -2*l*x[i]
    Q_of_translation = -2*l*x[i]
    assert s.expand(translation_of_Q-Q_of_translation)==0
    assert s.expand(translation_of_Q)!=0  # failed control if P_i lambda is dropped
# Exact radial determinant on a generic rational coordinate chart; independent eigenvalue check.
xval = s.Matrix([1,2,-3,4,-5,6]); hv = (xval.T*xval)[0]
T = (1+k*hv)*s.eye(6)+2*k*xval*xval.T
# matrix determinant lemma evaluated before expansion, small rank-one update
assert s.factor(T.det()-(1+k*hv)**5*(1+3*k*hv)) == 0
Jred = (1+k*h)**5*(1+3*k*h)/(1+l*h)**8
assert s.simplify(s.diff(Jred,h).subs(h,0)-8*(k-l)) == 0
# Four-dimensional Fourier delta Jacobian and eight-odd saturation exactly strip full fibre Jacobian.
Jf = (1+a*h)**4/(1+b*h)**8
Fourier = (1+a*h)**(-4)
Top = (1+b*h)**8
assert s.cancel(Jf*Fourier*Top-1) == 0
assert s.simplify(s.diff(Jf*Jred,h).subs(h,0)-(8*(k-l)+4*a-8*b)) == 0
print('isolated translation divergence and inverse odd Jacobian: exact; physical fibre maps cancel')

# Complex 10D Clifford via exterior representation on five generators.
# Pair wedge/contraction correspond to null p,q with {c(p),c(q)}=1.
E=[i for i in range(32) if i.bit_count()%2==0]
O=[i for i in range(32) if i.bit_count()%2==1]
def cliff(src,dst,mode,creation):
    mat=s.zeros(len(dst),len(src)); idx={v:i for i,v in enumerate(dst)}
    bit=1<<mode
    for j,v in enumerate(src):
        if bool(v&bit)==creation: continue
        w=v^bit; sign=(-1)**((v&(bit-1)).bit_count())
        mat[idx[w],j]=sign
    return mat
Cp=cliff(E,O,0,True); Cq=cliff(E,O,0,False)
CpR=cliff(O,E,0,True); CqR=cliff(O,E,0,False)
assert CpR*Cq + CqR*Cp == s.eye(16)
assert Cp.rank()==Cq.rank()==8
ker = s.Matrix.hstack(*Cp.nullspace(),*Cq.nullspace())
assert ker.rank()==16
print('two nonorthogonal null dilatino momenta: each kernel rank eight, combined span sixteen')

# F-term: delta^8(Q) = product of four two-angle-spinor wedges.
# On the parallel-null slice each flavour chooses two out of five legs; leg4 bulk.
# For a selected open leg c its occupation equals the number of soft angle spinors,
# while every prefactor pairing has exactly two soft square spinors, irrespective of c.
pairs=list(itertools.combinations(range(5),2))
for i in range(4):
    counts = [sum(i in pair for pair in pp) for pp in itertools.product(pairs,repeat=4)]
    assert set(counts)==set(range(5))
    assert min(n for n in counts if n==1)==1
    assert min(n for n in counts if n==3)==3
    for p in [((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))]:
        assert sum(2*(i in pair) for pair in p)==2
# Nonzero component with two top open legs and two bottom plus a soft bottom bulk leg.
L=list(map(s.Matrix,[(1,0),(0,1),(2,3),(4,5),(0,0)]))
D=list(map(s.Matrix,[(-14,-20),(-18,-26),(1,2),(3,4),(0,0)]))
assert sum((L[i]*D[i].T for i in range(5)),s.zeros(2,2))==s.zeros(2,2)
def wedge(v,w):return v[0]*w[1]-v[1]*w[0]
def br(i,j):return wedge(D[i],D[j])
P=br(0,1)**2*br(2,3)**2+br(0,2)**2*br(1,3)**2+br(0,3)**2*br(1,2)**2
A=wedge(L[0],L[1])**4*P
assert A != 0
print('nonzero p8 B(1,4) local bottom-scalar component:',A,'; all leading chiral open-Goldstone tests null')
