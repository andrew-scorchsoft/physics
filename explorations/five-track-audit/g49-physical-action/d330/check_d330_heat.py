"""D330 finite affine tachyon heat measure. Numerical tests corroborate exact local formulas."""
import math
import numpy as np
import sympy as sp
from numpy.polynomial.hermite import hermgauss
from itertools import product

# AMO conventions. For off-diagonal 2x2 blocks, quaternion coefficient
# conjugation implements Hermiticity of each of the four Phi_mu.
sig = [sp.eye(2), -sp.I*sp.Matrix([[0,1],[1,0]]), -sp.I*sp.Matrix([[0,-sp.I],[sp.I,0]]), -sp.I*sp.diag(1,-1)]
t = sp.symbols('t',positive=True,real=True)
C = sp.Matrix([[1,1],[0,0]])
D = sp.Matrix([[0,0],[-1,1]])
B0 = sp.BlockMatrix([[sp.zeros(2),C],[D,sp.eye(2)]]).as_explicit()
H = sp.Matrix([[t,-t,0,0]])
I2 = sp.eye(2)
I4 = sp.eye(4)
Phi = [sp.zeros(2) for _ in sig]
for i in range(2):
    for j in range(2):
        block=B0[2*i:2*i+2,2*j:2*j+2]
        for n,S in enumerate(sig): Phi[n][i,j]=sp.simplify(sp.trace(S.H*block)/2)
assert all(P==P.H for P in Phi)
assert sum((sp.kronecker_product(P,S) for P,S in zip(Phi,sig)),sp.zeros(4))==B0

G_exact = []
for x, expected in [(0,t**4/(3*t**2+1)**2),(1,t**4/(t**2+1)**2)]:
    M=H.col_join(B0-x*I4)
    assert M.rank()==3
    v=M.nullspace()[0]
    v=sp.simplify(v/sp.sqrt((v.H*v)[0]))
    N=sp.Matrix.hstack(*M.H.nullspace())
    Pc=sp.simplify(N*(N.H*N).inv()*N.H)
    J=sp.Matrix.hstack(*[sp.zeros(1,1).col_join(sp.kronecker_product(I2,S)*v) for S in sig])
    G=sp.simplify(sp.re(J.H*Pc*J))
    assert sp.simplify(G.det()-expected)==0
    G_exact.append(G)
    print(f'Exact det G at x={x}:', sp.factor(G.det()), 'weight:', sp.simplify(1/sp.sqrt(G.det())))
print('All exact Hermitian-coefficient and rank/projection identities passed.')

sig_n = np.array([np.array(S,dtype=complex) for S in sig])
B_n = np.array(B0,dtype=complex)
K_n = np.array([np.kron(np.eye(2),S) for S in sig_n])
def small_eigs(x,tval):
    # x shape (...,4)
    B = B_n[None] - np.einsum('na,aij->nij',x,K_n)
    H = np.broadcast_to(np.array([tval,-tval,0,0],complex),(len(x),1,4))
    M=np.concatenate((H,B), axis=1)
    return np.linalg.eigvalsh(M.conj().transpose(0,2,1)@M)

# First numerical check: arbitrary directions confirm the actual lowest
# eigenvalue quadratic Taylor coefficient by finite differences, independent
# of the symbolic normal block calculation.
rng=np.random.default_rng(330)
directions=rng.normal(size=(24,4));directions/=np.linalg.norm(directions,axis=1,keepdims=True)
for tval in (0.5,1.,2.):
    for x0,Gs in zip((np.zeros(4),np.array([1.,0,0,0])),G_exact):
        G=np.array(Gs.subs(t,tval),dtype=float)
        ref=np.einsum('ni,ij,nj->n',directions,G,directions)
        eps=2e-5
        yy=small_eigs(x0+eps*directions,tval)[:,0]/eps**2
        assert np.max(np.abs(yy-ref))<1e-3, (tval,x0,yy,ref)
print('Finite eigenvalue slopes passed at both defects, 3 t values × 24 directions.')

# Second numerical check: approximate each disjoint Euclidean radius .4
# ball by 4-D tensor Gauss-Hermite quadrature in the anisotropic core.
# u is held finite; direct heat trace retains every singular value.
nodes,weights=hermgauss(13)
zz=np.array(list(product(nodes,repeat=4)))
ww=np.prod(np.array(list(product(weights,repeat=4))),axis=1)
znorm=np.einsum('ni,ni->n',zz,zz)
def normal_ball_heat(tval,x0,Gs,u):
    G=np.array(Gs.subs(t,tval),dtype=float)
    evals,Q=np.linalg.eigh(G)
    Ainv=Q@np.diag(1/np.sqrt(evals))@Q.T
    yy=zz@Ainv.T/u
    mask=np.linalg.norm(yy,axis=1)<.4
    eigs=np.maximum(small_eigs(x0+yy[mask],tval),0.)
    tr=np.exp(-u*u*eigs).sum(axis=1)
    return np.sum(ww[mask]*tr*np.exp(znorm[mask]))/(np.pi**2*np.sqrt(np.linalg.det(G)))
for tval in (0.5,1.,2.):
    expected=4+2/tval**2
    for u in (100.,300.,1000.):
        parts=[normal_ball_heat(tval,x0,Gs,u) for x0,Gs in zip((np.zeros(4),np.array([1.,0,0,0])),G_exact)]
        approx=sum(parts)
        print(f'Core mass/π² t={tval:g}, u={u:g}: {parts[0]:.9f} + {parts[1]:.9f} = {approx:.9f}; exact {expected:.9f}')
    assert abs(approx-expected)<.01*expected
# Quadrature at u→∞ is a numerical diagnostic, not the DCT proof.

# Exact block reduction for two coalescing commuting positions:
# fixed H with equal spin amplitudes h, separation s/u; after y=u*x.
# Two orthogonal spin directions are free. The other pair has eigenvalues
# |y|²+s²/4+u²h² ± sqrt(u⁴h⁴+s² y0²). Stable formula for the low correction.
# Integrate transverse y directly; remaining y0 uses 1D Gauss-Hermite.
nodes1,w1=hermgauss(80)
h=1.
for s0 in (0.,.5,2.,4.):
    exact=2+math.exp(-s0*s0/4)
    for u in (10.,100.,1000.):
        A=u*u*h*h
        root=np.sqrt(A*A+(s0*nodes1)**2)
        low=s0*s0/4-(s0*nodes1)**2/(A+root)
        high=s0*s0/4+A+root
        value=2+np.dot(w1,np.exp(-low)+np.exp(-high))/math.sqrt(math.pi)
        print(f'Collision s={s0:g}, u={u:g}: {value:.10f}, exact limit {exact:.10f}')
    assert abs(value-exact)<1e-4
print('All checks passed; numerical examples are finite CP matrices only.')
