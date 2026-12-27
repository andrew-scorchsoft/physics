from dt import *
for f in sys.argv[1:]:
    P,u,a,q2,z=load(f); w=P.smooth(u); r,J,_,_=P.resj(u,a,q2); W0,Rc,lm=geom(P,u,q2)
    print(f,'res',np.abs(r).max((0,1)).round(6),'dref',np.abs(w-P.refu).max((0,1)).round(3),'W0/Rc %.3f'%(W0/Rc),'max|Y q2| %.3f'%np.abs(u[...,2]*P.Y.reshape(P.nR,P.nc)).max(), 'aniso %.3f'%np.abs(u[...,1:5]-w[...,1:5])[...,[0,2,3]].max())
    n=len(P.R); 
    for i in range(0,n,9): print('   R %.4f q1 %.3f ref %.3f q2ref %.3f  spread q1 %.3f q2 %.3f q4 %.3f q5 %.3f'%(P.R[i],w[i,0,0],w[i,0,1],np.abs(u[i,:,2]).max()*P.R[i],np.ptp(u[i,:,0]),np.ptp(u[i,:,1]),np.ptp(u[i,:,3]),np.ptp(u[i,:,4])))
