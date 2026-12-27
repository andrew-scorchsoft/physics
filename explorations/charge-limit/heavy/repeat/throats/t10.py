from th import *
P,u,a,q2,z=load(sys.argv[1]); dl=float(sys.argv[2]); hs=.055; W0,Rc,_=geom(P,u,q2)
B=newP(P,0.,.5*Rc*np.exp(-dl),hs,44); v,sl=surg(P,u,B,Rc,dl); w,_=surg(P,P.refu,B,Rc,dl); w[...,2]=0; w[...,5:]=0; B.setref(w,direct=True); print(B.nR,P.nR)
r=sol(B,v,a,q2,LU(),14,True); print(r[3],r[1])
