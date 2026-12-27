from t12 import *
L=60;n=2400
_,n0,Z0=pickle.load(open('../out/int045.pkl','rb'));Y0=Z0[:-2].reshape(-1,7);
L0,nn,_=_ if False else (Z0[-2],n0,0)
Z0=ext(Z0,L,n,.45)
qL=np.zeros(7*(n+1)+2);qL[-2]=1
def go(pot,X,x=None,e=None,**k):
    base=right_int()
    if e is not None:
        P=BVP(mesh(n),base,pot=pot);qe=np.zeros_like(qL);qe[-1]=1
        return P.solve(X,lambda V:([V[-2]-L,V[-1]-e],np.vstack([qL,qe])),**k)
    def g(y,e_):
        return np.concatenate([base(y,e_),[ (np.sqrt((-1+np.sqrt(1-4*LAM*AL*(y[0]**2*y[5]/e_)**2))/(-2*LAM)))/x-1]])
    P=BVP(mesh(n),g,pot=pot);return P.solve(X,lambda V:([V[-2]-L],qL[None]),**k)
for target in (.5,1.,1.2,1.5,2.,3.):
    Z=go(1.,Z0,e=.45,maxit=40);p=1.
    for p in np.linspace(1,target,1+int(abs(target-1)/.02+.5))[1:]:
        Z=go(p,Z,e=.45,maxit=30,damp=.2)
        if Z is None: print('lost',p);break
    if Z is None: continue
    Y=Z[:-2].reshape(-1,7).T;x=rthroat(Z[-1],Y[:,-1]);print('alpha=%.3f start x=%.4f at e2/a=2.025'%(.1*target,x));fac=1.03;k=0;Zp=None;prn=x
    while x<400 and fac>1.0005 and k<300:
        k+=1;G=Z if Zp is None else Z+(Z-Zp)*np.log(fac)/np.log(x/xp)
        W=go(target,G,x=x*fac,maxit=10,damp=.5)
        if W is None or abs(W[-1]-Z[-1])>.01 or not np.isfinite(W).all(): fac=1+(fac-1)/2;continue
        Zp,xp=Z,x;Z=W;x*=fac;fac=min(1+(fac-1)*1.3,1.1);b=Z[-1]**2/.1;n2=nh(x,Z[-1])[2]
        if x>prn*1.35 or n2<1e-4: prn=x;Y=Z[:-2].reshape(-1,7).T;print('   x=%.3f e2/a=%.6f nu2=%.6f nod=%d'%(x,b,n2,(np.diff(np.sign(Y[2]))!=0).sum()),flush=True)
        if n2<1e-4: break
    print('   end x=%.3f e2/a=%.6f nu2=%.6f'%(x,Z[-1]**2/.1,nh(x,Z[-1])[2]))
