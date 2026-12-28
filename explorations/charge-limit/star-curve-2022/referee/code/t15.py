from t12 import *
from scipy.optimize import least_squares
ee=np.array([.42,.43,.44,.45,.455,.46])
for nm,xx in(('claimed',[4.54,5.13,5.96,7.35,8.60,11.06]),('mine',[4.5383,5.1262,5.9565,7.34775,8.60810,11.24931])):
    xx=np.array(xx)
    for sel in(slice(0,6),slice(2,6)):
        b=min((least_squares(lambda q:q[0]*np.abs(q[1]-ee[sel])**-q[2]+(q[3] if len(q)>3 else 0)-xx[sel],[1,es,.5]) for es in(.463,.465,.47)),key=lambda r:r.cost);print(nm,sel,'x=A(e*-e)^-p: e*=%.5f p=%.3f rms %.3f'%(b.x[1],b.x[2],np.sqrt(np.mean(b.fun**2))))
    for es in (.4639,.4655,.468,.4714):
        b=least_squares(lambda q:q[0]*(es-ee)**-q[1]+q[2]-xx,[1,.5,0]);print('   fixed e*=%.4f with offset: p=%.3f rms %.4f'%(es,b.x[1],np.sqrt(np.mean(b.fun**2))))
# self-interaction dependence at e=.465 on BF line and end point
L=60;n=2400
_,n0,Z0=pickle.load(open('../out/crit.pkl','rb'));Z0=np.concatenate([np.array([np.interp(np.linspace(0,L,n+1),np.linspace(0,Z0[-2],n0+1),Z0[:-2].reshape(-1,7)[:,j]) for j in range(7)]).T.ravel(),[L,Z0[-1]]])
q=np.zeros((2,7*(n+1)+2));q[0,-2]=1;q[1,-1]=1
Z=Z0
for e in np.linspace(.46393,.465,30): 
    P=BVP(mesh(n),rfree);Z=P.solve(Z,lambda V:([V[-2]-L,V[-1]-e],q),maxit=25,damp=.2)
for pot in(1.000001,1.2,1.5,2,3):
    P=BVP(mesh(n),rfree,pot=pot);W=P.solve(Z,lambda V:([V[-2]-L,V[-1]-.465],q),maxit=40,damp=.1)
    if W is None: print('pot',pot,'fail');break
    Z=W;Y=Z[:-2].reshape(-1,7).T;x=rthroat(.465,Y[:,-1]);k=nh(x,.465)[1];z=Y[3,-1]/Y[2,-1]/k+.5;print('pot',pot,'x %.4f psi0 %.4f b0 %.4f c=%.3f nod %d'%(x,Y[2,0],Y[4,0],1/z-L*k,(np.diff(np.sign(Y[2]))!=0).sum()),flush=True)
# critical endpoint e_c vs potential strength
from t6 import right_nu
Z=Z0;q1=q[:1]
for pot in(1.000001,.95,.9,.85,.8,.75,.7,.65,.6,.55,.5,.4,.3,.2,.1,.05):
    P=BVP(mesh(n),right_nu(0.),pot=pot);W=P.solve(Z,lambda V:([V[-2]-L],q1),maxit=40,damp=.1)
    if W is None: print('pot',pot,'fail');break
    Z=W;Y=Z[:-2].reshape(-1,7).T;e=Z[-1];print('endpoint pot %.2f e_c=%.6f e2/a=%.5f x_c=%.4f psi0 %.4f'%(pot,e,e*e/.1,rthroat(e,Y[:,-1]),Y[2,0]),flush=True)
