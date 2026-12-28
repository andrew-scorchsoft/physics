"""take deep e=.45 star, lower e at fixed L, then trace family back out of the throat"""
from btrace import *
def deep(e1,R=100.,lnh=-15):
    d=pickle.load(open('../out/e045.pkl','rb'));
    i=[k for k,(j,n,X) in enumerate(d['sols'])][3] # Nmin ~ 1e-11
    j,n,X=d['sols'][3];e=.45
    P=BVP(mesh(n),scalar_right(R));q=np.zeros((2,len(X)));q[0,-1]=1;q[1,-2]=1;L0=X[-2]
    while abs(e-e1)>1e-12:
        e2=e+np.clip(e1-e,-.005,.005);X=P.solve(X,lambda Z:([Z[-1]-e2,Z[-2]-L0],q),maxit=25,damp=1.)
        if X is None: raise SystemExit('lost %g'%e2)
        e=e2
    return n,X
if __name__=='__main__':
    e=float(sys.argv[1]);n,X=deep(e);C=Cont(e,100.,n)
    print(C.obs(X));p0=np.zeros(C.nx);p0[-2]=-1
    trace(C,X,p0=p0,stop=lambda o:o['psi0']<.05 or o['Nmin']<1e-22 or o['psi0']>12,out=f'../out/tf{e}.pkl',nmax=int(sys.argv[2]),tmax=float(sys.argv[3]),dsmax=.1,verb=10)
