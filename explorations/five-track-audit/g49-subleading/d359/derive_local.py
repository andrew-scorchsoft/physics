from check_forward_ward import *

def derive(seed):
    L,P=make(seed);A=L[:,:4]; S=(-A.inv()*L[:,4:]).col_join(s.eye(8))
    q=[L[:,2*i:2*i+2]*S[2*i:2*i+2,:] for i in range(6)]
    mm=s.zeros(28)
    for tri in it.combinations(range(6),3):
        if 0 not in tri:continue
        pp=sum((P[i] for i in tri),s.zeros(4)); p2=pf(pp)
        if p2==0: raise ValueError('degenerate')
        ll=sum((q[i] for i in tri),s.zeros(4,8)); X=ll.T*dual(pp)*ll
        x=s.Matrix([X[i,j] for i,j in pair8]);mm+=x*x.T/p2
    # B_{ij} as antisym wedge of two Q slots of same R; coefficients in quotient exterior^2
    U={}
    for i,j in it.combinations_with_replacement(range(6),2):
        qi,qj=q[i],q[j]
        U[i,j]=s.Matrix([[qi[A,a]*qj[B,b]-qi[A,b]*qj[B,a]-qi[B,a]*qj[A,b]+qi[B,b]*qj[A,a] for a,b in pair8] for A,B in pairs])
    E=s.Matrix([[s.LeviCivita(A,B,C,D) for C,D in pairs] for A,B in pairs])
    mms={key:s.zeros(28) for key in ['A22','B22','A211','B211','1111']}
    # first R pair unordered, second unordered. count ordered multiplicity.
    for (i,j),(k,l) in it.product(U,repeat=2):
        pattern=sorted(([i,j,k,l].count(x) for x in set([i,j,k,l])),reverse=True)
        if pattern==[2,2]: key='A22' if i==j else 'B22'
        elif pattern==[2,1,1]:key='A211' if i==j or k==l else 'B211'
        elif pattern==[1,1,1,1]: key='1111'
        else:continue
        mult=(1 if i==j else 2)*(1 if k==l else 2)
        mms[key]+=mult*U[i,j].T*E*U[k,l]
    # Solve Ward equation in quotient
    Ds=[]
    for b in range(4):
        v=s.Matrix([(1 if j%2==0 else -1)*L[b,(j^1)] for j in range(12)])[4:,:]
        D=s.zeros(8,28)
        for kk,(i,j) in enumerate(pair8):D[j,kk]=v[i];D[i,kk]=-v[j]
        Ds.append(D)
    cols=[s.Matrix.vstack(*[(D*m).reshape(8*28,1) for D in Ds]) for m in mms.values()]
    mat=s.Matrix.hstack(*cols); target=-s.Matrix.vstack(*[(D*mm).reshape(8*28,1) for D in Ds]);
    print('seed',seed,'local matrix ranks',mat.rank(), 'matrix nonzero entries',[sum(bool(x) for x in v) for v in mms.values()])
    sol=mat.gauss_jordan_solve(target); print('solution',sol)
    vals=sol[0].subs({x:0 for x in sol[0].free_symbols}); total=mm+sum((c*m for c,m in zip(vals,mms.values())),s.zeros(28)); assert all(D*total==s.zeros(8,28) for D in Ds)
    print('explicit vals', vals.T)
    return vals
if __name__=='__main__':
    for seed in range(12):
        try: derive(seed)
        except (ValueError,ZeroDivisionError) as e: print('SKIP/fail',seed,str(e))
