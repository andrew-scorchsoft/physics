from t5 import *
_,_,_,Z=pickle.load(open('../out/intdn.pkl','rb')) if False else (0,0,0,None)
I=Int(60,2400);Z=ext(X,60,2400,.45)
for e in [.45,.44,.43,.42,.41,.4,.39,.38,.37,.365]: Z=I.at(Z,e,maxit=30,damp=.3)
p=np.zeros(I.nx);p[-1]=-1;t=I.tangent(Z,p0=p);ds=.1;mn=1
for k in range(120):
    W=I.step(Z,t,ds,maxit=9)
    if W is None: ds/=2;continue
    t=I.tangent(W,prev=t);Z=W;ds=min(ds*1.2,.2);o=I.obs(Z);mn=min(mn,o['e'])
    if k%8==0: print(' '.join(f"{q}={o[q]:.6g}" for q in('e','x','psi0','b0','nu2','nod')))
print('min e',mn)
