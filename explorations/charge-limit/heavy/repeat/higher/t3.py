from disc import *
f=sys.argv[1]; nR,nc=int(sys.argv[2]),int(sys.argv[3]); eps=float(sys.argv[4]); ne=float(sys.argv[5]) if len(sys.argv)>5 else 0
P0,u0,a,q2=old.load(f); print(P0.sP); smp=sample_old(P0,u0)
d=P0.diag(u0,q2); k=(-d['gtt'][5:-5,-1]*np.exp(2*P0.s[5:-5])).argmin()+5; c=np.polyfit(P0.s[k-2:k+3]-P0.s[k],np.log(-d['gtt'][k-2:k+3,-1]*np.exp(2*P0.s[k-2:k+3])),2); s0=P0.s[k]-c[1]/2/c[0]; print('centre',s0,np.exp(s0))
P=Disc(nR=nR,nc=nc,z0=np.exp(s0),eps=eps,Dl=P0.Dl); u=P.build(smp); P.c7=.02; rep(P,u,a,q2,'interp'); P.setref(u); t=time.time(); u,ok=newt(P,u,a,q2,itmax=25); print('time',time.time()-t); rep(P,u,a,q2,str(ok))
Vm=lg.legvander(P.y,nc-1)
for F in range(7): c=np.abs(np.linalg.solve(Vm,u[:,:,F].T)); i=c[-3:].max(0).argmax(); print('  f%d tail %.1e R=%.3f'%(F,c[-3:].max(),P.R[i]),' '.join('%.0e'%q for q in c[::4,i]))
np.savez('t3_%d_%d.npz'%(nR,nc),u=u,a=a,q2=q2,c7=P.c7,**P.par())
