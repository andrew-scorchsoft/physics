#!/usr/bin/env python3
"""Independent review of D383 remote bulk counting and five-point zero."""
import itertools
import sympy as sp


# Analytic inequality with b>=1, c>=0. Independent enumerated check across
# all allowed small Euler graphs; no claim they all yield physical amplitudes.
for e, expectedT, expectedDegree in [(0,2,18),(1,1,14),(2,1,14)]:
    T = min(b-1+c for b in range(1,20) for c in range(20)
            if b+e+2*c>=4)
    assert T == expectedT
    assert 4+4*T+6 == expectedDegree
    assert T == (4-e)//2  # ceil((3-e)/2)

# Fixture generation from a Q matrix: dotted contraction rows are two
# independent members of nullspace Q. For five hard legs choose two
# independent null vectors among three (generic on the chosen slice).
def minors_nonzero(A):
    return all(A[:,[i,j]].det() != 0
               for i,j in itertools.combinations(range(A.cols),2))

def exterior_map(v, n, degree, wedge):
    src=list(itertools.combinations(range(n),degree))
    target_degree=degree+(1 if wedge else -1)
    if not 0<=target_degree<=n:
        return sp.zeros(0,len(src))
    dst=list(itertools.combinations(range(n),target_degree))
    idx={t:i for i,t in enumerate(dst)}
    M=sp.zeros(len(dst),len(src))
    for col, comb in enumerate(src):
        for i in range(n):
            if wedge:
                if i in comb:
                    continue
                sign=(-1)**sum(j<i for j in comb)
                row=idx[tuple(sorted((i,)+comb))]
            else:
                if i not in comb:
                    continue
                sign=(-1)**comb.index(i)
                row=idx[tuple(j for j in comb if j!=i)]
            M[row,col]+=sign*v[i]
    return M

def joint_dims(Q,D):
    n=Q.cols
    assert Q.rank()==2 and D.rank()==2
    assert Q*D.T==sp.zeros(2)
    dims=[]
    for deg in range(n+1):
        matrices=[exterior_map(list(Q.row(i)),n,deg,True) for i in range(2)]
        matrices += [exterior_map(list(D.row(i)),n,deg,False) for i in range(2)]
        M=sp.Matrix.vstack(*matrices)
        dims.append(M.cols-M.rank())
    return dims

fixtures=[sp.Matrix([[1,0,1,1],[0,1,1,-1]]),
          sp.Matrix([[1,4,2,-1],[2,-3,5,1]])]
for i,Q in enumerate(fixtures):
    D=sp.Matrix.hstack(*Q.nullspace()).T
    assert minors_nonzero(Q) and minors_nonzero(D)
    dims=joint_dims(Q,D)
    assert dims == [0,0,1,0,0],dims
    assert dims[3]==0 and dims[1]==0
    print("Four hard legs fixture",i+1,"joint exterior dimensions",dims)

Q5=sp.Matrix([[1,0,2,1,-3],[0,1,1,-2,4]])
# Choose a generic 2-plane in the 3-dim nullspace, physically rank two.
ns=sp.Matrix.hstack(*Q5.nullspace())
D5=(ns*sp.Matrix([[1,3],[2,-1],[4,2]])).T
assert Q5.rank()==2 and D5.rank()==2
dims5=joint_dims(Q5,D5)
assert dims5 == [0,0,1,1,0,0],dims5
print("Five hard legs joint exterior dimensions",dims5)
print("Remote degree and five-point scalar-soft ranks independently pass within stated hypotheses.")
