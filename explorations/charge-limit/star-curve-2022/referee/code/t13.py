from t12 import *
from outer import outer
import json
def core_x(X,e,x0,L,n,**k):
    def g(y,e):
        r,w,s,p,b,E,k=y;x=np.sqrt((-1+np.sqrt(1-4*LAM*AL*(r*r*E/e)**2))/(-2*LAM));return np.array([w,x/x0-1])
    P=BVP(mesh(n),g);q=np.zeros((2,7*(n+1)+2));q[0,-2]=1;q[1,-1]=1
    return P.solve(X,lambda V:([V[-2]-L,V[-1]-e],q),**k)
def zat(Z,frac):
    Y=Z[:-2].reshape(-1,7).T;n=Y.shape[1]-1;j=int(n*frac);return Y[3,j]/Y[2,j],j/n*Z[-2]
L=90;n=3600
_,n0,Z=pickle.load(open('../out/crit.pkl','rb'));Z=np.concatenate([np.array([np.interp(np.linspace(0,L,n+1),np.linspace(0,Z[-2],n0+1),Z[:-2].reshape(-1,7)[:,j]) for j in range(7)]).T.ravel(),[L,Z[-1]]])
if sys.argv[1]=='depth':
    e=.465;x=20.29;
    for ee in np.linspace(.46393,.465,25): Z=core_x(Z,ee,xBF(ee)*.9999,L,n,damp=.2,maxit=30)
    print('core at .465 ok',Z is not None)
    xs=[36.77,36.7,36.5,36,35,34.4,33.848035,33.0778,31.9423,30.1748,28.5348]
    r={round(q['rmin'],3):q['L'] for q in pickle.load(open('../out/f.465.pkl','rb'))['rows']}
    for x in xs:
        Z=core_x(Z,e,x,L,n,damp=.2,maxit=30);f,k,n2=nh(x,e);kap=np.sqrt(-n2)
        q,s1=zat(Z,.5);z=q/k+.5; ph1=np.arctan2(kap,z)
        zo,to,_,_=outer(x,e,Tmax=45);ph2=np.arctan2(kap,zo)
        t=(np.pi-ph1-ph2)/kap  # throat length between reference points
        Lp=s1+t/k+to/k; rr=min(r,key=lambda v:abs(v-x));print('x=%.5f kappa=%.6f predicted proper length to R=1000: %.4f'%(x,kap,Lp),'full BVP: x=%.3f L=%.4f'%(rr,r[rr]) if abs(rr-x)<2e-3 else '',flush=True)
else:
    e=Z[-1];de=5e-5;Zp=None;ep=None;P=BVP(mesh(n),rfree);q=np.zeros((2,7*(n+1)+2));q[0,-2]=1;q[1,-1]=1;cnt=0
    ec=np.sqrt(13/60);u=np.log(ec-e);du=.1   # step in log(13/6-ish distance)
    Z=P.solve(Z,lambda V:([V[-2]-L,V[-1]-e],q),maxit=30);up=None
    while ec-np.exp(-0+u)<ec-3e-9 and cnt<400:
        cnt+=1;un=u-du;en=ec-np.exp(un);G=Z if up is None else Z+(Z-Zp)*(du/(up-u));
        W=P.solve(G,lambda V:([V[-2]-L,V[-1]-en],q),maxit=9,damp=1)
        if W is None: du/=2;
        else: Zp,up=Z,u;Z,u=W,un;du*=1.3 if du<.25 else 1
        if W is not None:
            Y=Z[:-2].reshape(-1,7).T;qz,s=zat(Z,.9);x=rthroat(Z[-1],Y[:,-1]);k=nh(x,Z[-1])[1];z=qz/k+.5
            print('13/6-b=%.4e e=%.9f x=%.5f x*sqrt(13/6-b)=%.6f c=%.4f c-ln x=%.4f psi0=%.6f b0=%.6f nod=%d'%(13/6-Z[-1]**2/.1,Z[-1],x,x*np.sqrt(13/6-Z[-1]**2/.1),1/z-s*k,1/z-s*k-np.log(x),Y[2,0],Y[4,0],int((np.diff(np.sign(Y[2]))!=0).sum())),flush=True)
        elif du<1e-5: print('stuck');break
