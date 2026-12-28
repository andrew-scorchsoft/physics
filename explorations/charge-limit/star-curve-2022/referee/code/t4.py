from btrace import *
d=pickle.load(open('../out/e045.pkl','rb'));n,X,t=d['last'];C=Cont(.45,100.,n)
X0=X+.01*t
def sys_(Z):
    F,J=C.P.res(Z,True);g=[Z[-1]-C.e,(C.wt*t*(Z-X0)).sum()]
    return sp.vstack([J,sp.csr_matrix(np.vstack([C.ec(),C.wt*t]))]).tocsc(),-np.concatenate([F,g])
Z=X0.copy()
for it in range(4):
    A,r=sys_(Z)
    for spec in('COLAMD','NATURAL','MMD_AT_PLUS_A'):
        lu=sl.splu(A,permc_spec=spec);dx=lu.solve(r);print(it,spec,np.abs(dx).max(),np.abs(A@dx-r).max(),np.abs(r).max(),lu.nnz)
    if it==0:
        F0=C.P.res(Z);v=np.random.randn(C.nx);h=1e-6;J=C.P.res(Z,True)[1];print('jac',np.abs((C.P.res(Z+h*v)-C.P.res(Z-h*v))/2/h-J@v).max(),np.abs(J@v).max())
    dx=sl.splu(A,permc_spec='NATURAL').solve(r);Z=Z+dx;i=np.argmax(np.abs(dx));print(i//7,i%7)
