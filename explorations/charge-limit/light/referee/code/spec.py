from sol import *
from numpy.polynomial import chebyshev as C
def coefs(f): # along axis 0, Lobatto in s
    N=f.shape[0]-1; j=np.arange(N+1); T=np.cos(np.pi*np.outer(j,j)/N); w=np.ones(N+1);w[0]=w[-1]=.5
    return 2/N*(w[:,None]*T.T*w[None,:]).T@ f *1.0 if False else (2/N)*(w[:,None]*(T*w[None,:]))@f
for fn in sys.argv[1:]:
    u,q,a,sp=load(fn);g=mk(*sp);U=u.astype(float).reshape(7,g.nx,g.ny)
    print(fn)
    for f in range(7):
        cx=np.abs(coefs(U[f])).max(1);cy=np.abs(coefs(U[f].T)).max(1)
        print(f+1,'x',' '.join(f'{v:.0e}' for v in cx[::6]),' y',' '.join(f'{v:.0e}' for v in cy[::10]))
    y=g.Y.x.astype(float); d=diag(g,u,q,a); K=d['Kf'].reshape(g.nx,g.ny)
    m=(y>.45)&(y<.95); np.set_printoptions(linewidth=170,precision=3,suppress=True)
    print(np.c_[y[m],U[:,0,m].T,K[1,m]][::2]); i=K.argmax()%g.ny; print(np.c_[g.X.x.astype(float),U[:,:,i].T,K[:,i]][:22:2])
