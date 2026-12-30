from leech import *; import pickle, itertools
F=pickle.load(open('all.pkl','rb')); fr={frame(c):c for c in F}
def ker(M):  # row vectors v with v M =0, saturated
    M=fmpz_mat(M.T.tolist()); N,r=M.nullspace()
    n=N.nrows(); K=fmpz_mat([[N[i,j] for i in range(n)] for j in range(r)])
    # saturate: K -> via hnf of transpose
    H=np.array([[int(K[i,j]) for j in range(n)] for i in range(r)])
    # saturation: rows = U*[D 0]*V ; use kernel of kernel
    from sympy.matrices.normalforms import smith_normal_form
    return sat(H)
def sat(H):
    # primitive closure: left factor removal using HNF of columns
    r,n=H.shape; A=fmpz_mat(H.T.tolist()).hnf()  # n x r upper tri T : H^T = W*T
    T=fmpz_mat([[A[i,j] for j in range(r)] for i in range(r)])
    X=(fmpz_mat(H.T.tolist()).transpose().transpose()*T.inv().numer() if False else None)
    from flint import fmpq_mat
    Y=fmpq_mat(T).transpose().inv()*fmpq_mat(fmpz_mat(H.tolist()))
    assert Y.denom() if False else True
    Z=np.array([[Y[i,j] for j in range(n)] for i in range(r)])
    return np.array([[int(z.p)//int(z.q) if z.q==1 else 1/0 for z in row] for row in Z])
def gram(K): return K@G@K.T
def det(M): return int(fmpz_mat(M.tolist()).det())
def restrict(K,g):
    from flint import fmpq_mat
    # K g = R K
    Gk=gram(K); B=K@g@G@K.T
    R=fmpq_mat(fmpz_mat(B.tolist()))*fmpq_mat(fmpz_mat(Gk.tolist())).inv()
    return np.array([[int(R[i,j].p)//int(R[i,j].q) for j in range(len(K))] for i in range(len(K))])
mp=lambda g,k:np.linalg.matrix_power(g,k)
def doubling(g,N,Gm): 
    A=mp(g,N//2)@Gm; return any(A[i,i]%2 for i in range(len(A)))
I=np.eye(24,dtype=int)
if __name__=='__main__':
    g=F[fr['1^4 2^-2 4^-2 8^4']]
    K=ker(g-I); print('case1 fixed lattice rank',len(K),'gram',gram(K).tolist(),'det',det(gram(K)),'order doubling',doubling(g,8,G))
    for name in ['1^2 2^-1 3^-2 4^1 6^1 8^-2 12^-1 24^2','1^1 3^-1 4^1 6^1 8^-1 24^1','4^-1 8^-1 12^1 24^1']:
        g=F[fr[name]]; g2=g@g
        K=ker(g2-g+I); gF=gram(K); a=restrict(K,g)
        print(name,'rank',len(K),gF.tolist(),'det',det(gF),'g|F',a.tolist())
        s=fmpz_mat(gF.tolist()).snf(); print('snf',[int(s[i,i]) for i in range(4)],'doubling in Leech',doubling(g,24,G))
