from t12 import *
from t6 import right_nu
L=60;n=2400
_,n0,Z0=pickle.load(open('../out/crit.pkl','rb'));Z0=np.concatenate([np.array([np.interp(np.linspace(0,L,n+1),np.linspace(0,Z0[-2],n0+1),Z0[:-2].reshape(-1,7)[:,j]) for j in range(7)]).T.ravel(),[L,Z0[-1]]])
q=np.zeros((1,7*(n+1)+2));q[0,-2]=1
for sg in(-1,1):
    Z=Z0;pot=1.;d=.002;Zp=None;pp=None;last=1.;k=0
    while .05<pot<3 and d>1e-6 and k<120:
        k+=1;pn=pot+sg*d;P=BVP(mesh(n),right_nu(0.),pot=pn);G=Z if Zp is None else Z+(Z-Zp)*(pn-pot)/(pot-pp)
        W=P.solve(G,lambda V:([V[-2]-L],q),maxit=9,damp=.5)
        if W is None or np.abs(W[2]-Z[2])>.1: d/=2;continue
        Zp,pp=Z,pot;Z,pot=W,pn;d=min(d*1.4,.05)
        if abs(pot-last)>.04 :
            last=pot;Y=Z[:-2].reshape(-1,7).T;e=Z[-1];print('alpha_eff=%.4f e2/a at endpoint=%.5f (13/6=2.16667) x_c=%.4f psi0*sqrt(pot) %.4f nod %d'%(.1*pot,e*e/.1,rthroat(e,Y[:,-1]),Y[2,0]*np.sqrt(pot),(np.diff(np.sign(Y[2]))!=0).sum()),flush=True)
    print('stop',pot,d)
