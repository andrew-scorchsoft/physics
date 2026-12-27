from dt import *
for f in sys.argv[1:]:
    P,u,a,q2,z=load(f); d=P.diag(u,q2); wt=P.wt; N,_=lapse2(P,u,q2); print(f,'a=%.5f q/qW=%.3f'%(a,np.sqrt(q2)/P.Dl))
    W=(P.X+1j*P.Y).reshape(P.nR,P.nc)
    # area 2 pi int sqrt(gphi gcc) dc ; along the ring: tangent dW = i W dtheta ; g_tan = gXX Y^2 -2 gXY X Y + gYY X^2
    X,Y=P.X.reshape(P.nR,P.nc),P.Y.reshape(P.nR,P.nc); gt=d['gss']*Y**2-2*d['gsw']*X*Y+d['gww']*X**2; th=np.sqrt(np.maximum(gt*d['gpp'],0))/P.sg[None]; A=2*np.pi*(th@wt); r=np.sqrt(A/4/np.pi)
    b=P.c>0
    for i in range(0,P.nR-6,max(1,P.nR//16)):
        ph=np.abs(d['phi'][i]); x=1/r[i]**2; nu2=.25+(P.Dl*(P.Dl-3))/(6+x)-q2*(3+x)/(6+x)**2
        print('  R %.2e lapse %.2e r_area %.5f  F2 %.4f..%.4f  2/r^2+6 %.4f K %.2f..%.2f phi %.2e nu^2(r) %.4f'%(P.R[i],np.sqrt(N[i]).mean(),r[i],-d['F2'][i].max(),-d['F2'][i].min(),2*x+6,d['K'][i].min(),d['K'][i].max(),ph.max(),nu2))
