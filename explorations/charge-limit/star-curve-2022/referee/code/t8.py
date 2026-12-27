from btrace import *
e=float(sys.argv[1]);C=Cont(e,60.,800);C.wt[4]=.05
X=guess(.1,e,60.,800);X=C.fixpsi(X,.1);p0=np.zeros(C.nx);p0[2]=1
trace(C,X,p0=p0,stop=lambda o:o['Nmin']<1e-14 or o['psi0']>float(sys.argv[3]),out=f'../out/m{e}.pkl',nmax=1500,tmax=float(sys.argv[2]),dsmax=.1,verb=20)
