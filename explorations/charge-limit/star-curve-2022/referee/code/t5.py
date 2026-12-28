from interior import *
L,n,X=pickle.load(open('../out/int045.pkl','rb'))
def ext(X,L2,n2,e):
    P=BVP(mesh(n2),None);Y=X[:-2].reshape(-1,7).T;L1=X[-2];t=np.linspace(0,L1,Y.shape[1]);tn=np.linspace(0,L2,n2+1)
    Z=np.array([np.interp(tn,t,Y[j]) for j in range(7)]);far=tn>L1
    Z[2,far]*=np.exp(-.45*(tn[far]-L1));Z[3,far]*=np.exp(-.45*(tn[far]-L1));return np.concatenate([Z.T.ravel(),[L2,e]])
def xBF(e):
    b=e*e/AL;s=2*((b-1)-np.sqrt((b-1)**2-b/6));t=s-1/3;return 1/np.sqrt(t) if t>0 else np.inf
def run(L2,n2,es,tag):
    I=Int(L2,n2);Z=I.at(ext(X,L2,n2,.45),.45,maxit=30);res=[]
    e0=.45;Zp=None
    for e in es:
        W=I.at(Z,e,maxit=30,damp=.5)
        if W is None: print('fail',e);break
        Z=W;o=I.obs(Z);o['xBF']=xBF(e);res.append(o);print(' '.join(f"{k}={o[k]:.8g}" for k in('e','x','xBF','nu2','psi0','b0','nod','Emid','Eex','psimid')),flush=True)
    pickle.dump((res,L2,n2,Z),open(f'../out/{tag}.pkl','wb'))
if __name__=='__main__':
    if sys.argv[1]=='dn': run(60,2000,[.45,.445,.44,.435,.43,.425,.42,.415,.41,.405,.4,.39,.38,.37,.36,.35,.34,.33,.32,.31,.3,.28,.26,.24,.22,.2],'intdn')
    else: run(300,6000,[.45,.4525,.455,.4575,.459,.46,.461,.462,.4625,.463,.4635,.464,.4643,.4646,.4648,.465,.4651,.4652,.4653,.4654],'intup')
