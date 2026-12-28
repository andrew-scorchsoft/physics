from btrace import *
e=float(sys.argv[1]);n=int(sys.argv[4]);C=Cont(e,60.,n);C.wt[4]=.02
X=guess(.5,e,60.,n);X=C.fixpsi(X,.5,maxit=30);p0=np.zeros(C.nx);p0[2]=1
import cont
trace(C,X,p0=p0,stop=lambda o:o['Nmin']<1e-14 or o['psi0']>float(sys.argv[3]),out=f'../out/g{e}_{n}.pkl',nmax=1500,tmax=float(sys.argv[2]),dsmax=.15,verb=10,hmax=1)
