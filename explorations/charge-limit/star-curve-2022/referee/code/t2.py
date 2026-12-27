from cont import *
for e in (.45,.25):
  for n in (400,800,1600):
    C=Cont(e,n=n);t=time.time();X=guess(.3,e,60,n);X=C.fixpsi(X,.3,verb=n==400);print(n,None if X is None else C.obs(X),time.time()-t)
