from btrace import *
d=pickle.load(open('../out/tf0.4.pkl','rb'))
s=[q for q in d['sols'] if 1.7<q[2][2]<1.9][0];j,n0,X=s;L,e=X[-2:];Y=X[:-2].reshape(-1,7).T
C=Cont(.4,100.,1500);C.wt[4]=.02;t=np.linspace(0,1,n0+1);Z=CubicSpline_(t,Y,axis=1)(C.P.s) if False else np.array([np.interp(C.P.s,t,Y[j]) for j in range(7)]);X=C.fixpsi(np.concatenate([Z.T.ravel(),[L,e]]),1.85,maxit=30)
for s0 in(1,-1):
    p=np.zeros(C.nx);p[2]=s0;trace(C,X,p0=p,stop=lambda o:o['Nmin']<1e-12 or o['psi0']>5.5,nmax=900,tmax=90,dsmax=.15,verb=100,hmax=1)
