from fd2 import *; import time
rng=np.random.default_rng(1); g=G2(10,ygrid(15),5,5.5); U=g.ads()+.05*rng.random(g.shape); U[...,6]+=.2; U[[0,-1]]=g.dbc(1.)[[0,-1]]; U[:,0]=g.dbc(1.)[:,0]
R,d,c=g.F(U,1.,True); X=rng.random(g.shape); e=1e-6
Rp=g.F(U+e*X,1.)[0]; Rm=g.F(U-e*X,1.)[0]; JX=(Rp-Rm)/2/e
nb=g.nt*nf; J=np.zeros((g.n,g.n))
for i in range(g.ny):
    for j,B in g.rowblocks(c,i): J[i*nb:i*nb+nb,j*nb:j*nb+nb]=B
Y=(J@X.ravel()); print('jac check rel',np.abs(Y-JX.ravel()).max()/np.abs(Y).max()); S=g.btsolve(c,Y[:,None])[:,0]; print('solve',np.abs(S-X.ravel()).max())
g=G2(20,ygrid(61),2,2.); U=g.ads(); t=time.time(); g.F(U,1.,True); print('eval',time.time()-t); t=time.time(); g.lin(U,1.); print('lin',time.time()-t)
