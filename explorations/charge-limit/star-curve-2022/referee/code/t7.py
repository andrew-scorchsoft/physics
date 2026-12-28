from btrace import *
e=float(sys.argv[1]);R=float(sys.argv[2]);d=pickle.load(open('../out/e045.pkl','rb'))
C=Cont(e,R,1000);X=guess(.1,e,R,1000);X=C.fixpsi(X,.1);p0=np.zeros(C.nx);p0[2]=1
trace(C,X,p0=p0,stop=lambda o:o['Nmin']<1e-26 or o['QN']>float(sys.argv[4]) or o['psi0']>12,out=f'../out/{sys.argv[3]}.pkl',nmax=1500,tmax=float(sys.argv[5]),dsmax=.3)
