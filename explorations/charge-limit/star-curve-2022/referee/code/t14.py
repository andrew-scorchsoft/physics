from btrace import *
e=float(sys.argv[1]);dm=float(sys.argv[2]);n=1200;C=Cont(e,60.,n);C.wt[4]=.3
X=guess(.5,e,60.,n);X=C.fixpsi(X,.5,maxit=30);p0=np.zeros(C.nx);p0[2]=1
C,X,t,rows=trace(C,X,p0=p0,stop=lambda o:o['Nmin']<1e-10 or o['psi0']>4.4,nmax=3000,tmax=float(sys.argv[3]),dsmax=dm,verb=100000,hmax=1)
mi=min(range(len(rows)-1),key=lambda i:rows[i]['ds'])
for r in rows[len(rows)//6::max(1,len(rows)//14)]: print('   ',e,' '.join('%s=%.5g'%(k,r[k]) for k in('psi0','b0','Om','QN','Nmin')))
