"""Transfer of the anomaly between two lattice actions through a G-symmetric simple topological interface:
a rational equivariant isometry sigma: Gamma1xQ -> Gamma2xQ, with phi1=phi2 on Gamma1 ^ sigma^-1 Gamma2."""
from q8 import *; from anomaly import *
def intersection(P1,P2,S):
    """columns: basis of {x in Z^n : P2^-1 S P1 x integral}"""
    A=P2.inv()*S*P1; n=A.shape[0]
    d=sp.ilcm(*[x.q for x in A]); d=int(d)
    M=np.array([[int(A[i,j]*d) for j in range(n)]+[d*int(i==j) for j in range(n)] for i in range(n)],dtype=object)
    K=nullspace_int(M)[:n,:]                      # generators of the sublattice
    U,D,V=snf(K); Ui=np.array([[int(x) for x in r] for r in sp.Matrix(U.tolist()).inv().tolist()],dtype=object)
    B=Ui.dot(D)[:,:n]; B2=sp.Matrix(A)*sp.Matrix(B.tolist())
    return B,np.array([[int(B2[i,j]) for j in range(n)] for i in range(n)],dtype=object)
def matches(s1,s2,S):
    """returns function(g1 list, g2 list)-> True if phases agree on the intersection up to a translation"""
    B1,B2=intersection(s1.P,s2.P,S); n=s1.N
    idx=abs(int(round(float(sp.Matrix(B1.tolist()).det()))))
    # sign function relating the two sets of operators on the sublattice: e2 = s(p) e1, s=+1 on basis
    b1=B1.T.dot(s1.L.B).dot(B1); b2=B2.T.dot(s2.L.B).dot(B2); D=(b1+b2)%2
    assert all(D[i,i]==0 for i in range(n)) and (D==D.T).all()
    def sgn(c): return F(int(sum(D[i,j]*c[i]*c[j] for i in range(n) for j in range(i+1,n)))%2,2)
    Bi=sp.Matrix(B1.tolist()).inv()
    acts={}
    def test(G1,G2):
        rows=[];rhs=[]
        for t,(g1,g2) in enumerate(zip(G1,G2)):
            if t not in acts:
                M=Bi*sp.Matrix(g1.M.dot(B1).tolist()); M=np.array([[int(M[i,j]) for j in range(n)] for i in range(n)],dtype=object)
                assert (B2.dot(M)==g2.M.dot(B2)).all(); acts[t]=M
            M=acts[t]
            for k in range(n):
                # g e1_p = e(phi1) e1_gp ; e2_p=s e1_p -> phi2 = phi1 + s(gp)-s(p)
                d=g1.phi(list(B1[:,k]))-g2.phi(list(B2[:,k]))+sgn(list(M[:,k]))
                rows.append([int(M[j,k])-int(j==k) for j in range(n)]); rhs.append(d)
        U,Dg,V=snf(np.array(rows,dtype=object))
        r=[sum((U[i,k]*rhs[k] for k in range(len(rhs))),F(0)) for i in range(len(rhs))]
        return all(isint(r[i]) for i in range(len(rhs)) if i>=n or Dg[i,i]==0)
    return idx,test
