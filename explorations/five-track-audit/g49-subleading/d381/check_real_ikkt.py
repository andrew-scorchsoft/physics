"""Exact checks for REAL-IKKT.md. Python 3 + SymPy. Keep assertions enabled."""
from itertools import product
from math import comb
import sympy as s

I, Q, root, tr = s.I, s.Rational, s.sqrt, s.trace

def comm(a, b):
    return a*b - b*a

def zero(a):
    if isinstance(a, s.MatrixBase):
        assert a.applyfunc(s.expand).is_zero_matrix, a
    else:
        assert s.expand(a) == 0, a

pauli = [s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-I],[I,0]]),s.diag(1,-1)]
e, kr = I*pauli[1], s.kronecker_product
S = [kr(e,s.eye(2)),kr(pauli[2],e),kr(pauli[0],e),
     I*kr(e,pauli[0]),I*kr(s.eye(2),e),I*kr(e,pauli[2])]
for a,b,c,d in product(range(4),repeat=4):
    zero(sum(M[a,b]*M[c,d] for M in S)+2*s.LeviCivita(a,b,c,d))
# Gaussian square 1/4, completeness -2, eight orders per pair partition.
assert Q(1,4)*(-2)*8 == -4
assert comb(4,2) % 2 == 0

def hermitian_basis(k):
    basis = []
    for i in range(k):
        for j in range(i+1,k):
            x = s.zeros(k)
            x[i,j] = 1
            basis.extend([(x+x.T)/root(2),I*(x-x.T)/root(2)])
    for j in range(1,k):
        basis.append(s.diag(*([1]*j+[-j]+[0]*(k-1-j)))/root(j*(j+1)))
    basis.append(s.eye(k)/root(k))
    return basis

def level(k):
    """Positive level 1. A cyclic flag with both complex arms nonzero for k>1."""
    basis = hermitian_basis(k)
    coord = lambda a: s.Matrix([tr(t*a).expand() for t in basis])
    m = k*k
    zero(s.Matrix.hstack(*(coord(b) for b in basis))-s.eye(m))
    F = s.zeros(k)
    for j in range(k-1):
        F[j+1,j] = root(k-1-j)
    X,Y = F*Q(3,5),F*I*Q(4,5)
    w,j = s.eye(k)[:,0]*root(k),s.zeros(1,k)
    zero(comm(X,Y)+w*j)
    zero(comm(X,X.H)+comm(Y,Y.H)+w*w.H-j.H*j-s.eye(k))
    # l_z h = i([h,X],[h,Y],hI,-Jh). L is the real Gram matrix.
    def flat(x,y,u,v):
        return s.Matrix(list(x)+list(y)+list(u)+list(v))
    action = s.Matrix.hstack(*(I*flat(comm(t,X),comm(t,Y),t*w,-j*t)
                                for t in basis))
    L = (action.H*action).applyfunc(s.expand)
    zero(L-L.conjugate())
    assert L.det() > 0
    # Compute D in the original (h0,h1,row,column) coordinates, and again
    # from the differential of the complex equation and orbit pairing.
    def D(x,y,u,v):
        p = comm(x,Y)+comm(X,y)+u*j+w*v
        q = comm(X.H,x)+comm(Y.H,y)-u*w.H+j.H*v
        return coord(p).col_join(coord(q))
    a = [(Y.H-Y)/(2*I),(Y+Y.H)/2,(X-X.H)/(2*I),(X+X.H)/2]
    sig = [I*p for p in pauli]+[s.eye(2)]
    z = [w,j.H]
    def spin(h0,h1,row,col):
        pair = [h0,h1]
        def coeff(v):
            r = z[v]*row-e[v,1-v]*col*z[1-v].H
            for u,t in product(range(2),range(4)):
                r += sig[t][u,v]*comm(a[t],pair[u])
            return coord(r)
        return coeff(0).col_join(coeff(1))
    # Hermitian generators are an orthonormal complex basis of sl(k).
    O,o = s.zeros(k),s.zeros(k,1)
    inputs = ([(b,O,o.T,o) for b in basis[:-1]]+[(O,b,o.T,o) for b in basis[:-1]]
              +[(O,O,s.eye(k)[r,:],o) for r in range(k)]
              +[(O,O,o.T,s.eye(k)[:,r]) for r in range(k)])
    cols,real = [],[]
    for h0,h1,row,col in inputs:
        x,y,u,v = h1,h0,-col,row
        d = D(x,y,u,v)
        zero(d-spin(h0,h1,row,col))
        zero(d[m:,:]-(action.H*flat(x,y,u,v))/I)
        zero(D(-y.H,x.H,-v.H,u.H)-
             (-d[m:,:].conjugate()).col_join(d[:m,:].conjugate()))
        cols.append(d)
        for factor in (1,I):
            dx,dy,du,dv = [factor*z0 for z0 in (x,y,u,v)]
            g = comm(dx,Y)+comm(X,dy)+du*j+w*dv
            h = (comm(dx,X.H)+comm(X,dx.H)+comm(dy,Y.H)+comm(Y,dy.H)
                 +du*w.H+w*du.H-dv.H*j-j.H*dv)
            real.append(coord(g+g.H).col_join(coord(I*(g-g.H))).col_join(coord(h)))
    dc,dr = s.Matrix.hstack(*cols),s.Matrix.hstack(*real)
    zero(dc*dc.H-s.diag(L,L))
    assert dc.cols-dc.rows == 2*(k-1)
    zero(dr*dr.T-4*s.diag(L,L,L))
    # Complex normal variance, excluding the orthonormal central generator.
    for Z in (X,Y):
        zero(sum(tr(t*Z)*tr(t*Z).conjugate() for t in basis[:-1])-tr(Z*Z.H))

for k in range(1,4):
    level(k)
print("Positive levels k=1,2,3. Spin pencil, quaternionic pairing, normal and odd Gram factors OK.")

# Columns are powers of 2, pi, k, width and det L. Leave V_k intact.
k = s.Symbol("k",integer=True,positive=True)
m,n = k*k,k*k-1
powers = s.Matrix([
    [-6,-Q(3,2),-Q(3,2),-3*m/2,0],       # trace kernel and relative width
    [2*k,0,0,0,0],                        # doublet measure
    [3*m,3*m/2,0,3*m/2,-Q(3,2)],         # three normal directions
    [0,3*m,0,0,-3],                       # six transverse directions
    [1,1,Q(1,2),0,Q(1,2)],                # full group orbit
    [0,0,0,0,4],                          # four heavy determinants
    [4*(k-1),2*(k-1),0,0,0]])             # horizontal Euler coefficient
total = s.ones(1,powers.rows)*powers
K = s.Matrix([[6*k-6,4+2*(k-1),0,0,0]])
L = s.Matrix([[3*n,9*n/2,0,0,0]])
zero(total-K-L+s.Matrix([[0,0,1,0,0]]))
zero(total.subs(k,1)-s.Matrix([[0,4,-1,0,0]]))  # k^(-1) evaluates to 1

# Enumerate diagrams independently. P[d] and Q1[d] are the full-space
# partition count and the sum of all offsets. The mass series is log P.
# The D moment is Q1/P, i.e. minus the t derivative of log P(t) at t=0.
limit = 26
P, Q1 = [0]*(limit+1), [0]*(limit+1)
P[0] = 1
for j in range(1,limit+1):
    for diagram in s.utilities.iterables.partitions(j):
        rows = sorted((w for w,h in diagram.items() for i in range(h)), reverse=True)
        P[j] += 1
        Q1[j] += sum(i*w+w*(w-1)//2 for i,w in enumerate(rows))
E, D = [0]*(limit+1), [0]*(limit+1)
for j in range(1,limit+1):
    E[j] = P[j]-sum(Q(i,j)*E[i]*P[j-i] for i in range(1,j))
    D[j] = Q1[j]-sum(D[i]*P[j-i] for i in range(1,j))
    div = s.divisors(j)
    assert E[j] == sum(Q(1,d) for d in div)
    assert D[j] == sum(d*(d-1) for d in div)
    assert (j*E[j]+D[j])/s.Integer(j*j) == sum(Q(1,d*d) for d in div)
print("All measure powers cancel as stated. Connected coefficients and pure ratios OK through k=26.")

