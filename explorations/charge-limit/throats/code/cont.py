# continuation in throat radius r at fixed Delta.  usage: cont.py Delta rmin rmax
import sys,pickle;from bvp import *;from shoot import *
import warnings;warnings.filterwarnings('ignore')
def newgrid(De,r,L=1e10,n=24,w=.7,a=None):
    a=a or .15*min(1,max(r,.02));T=np.log1p(L*max(1,1)/a);return Sol(De,a,np.linspace(0,T,int(T/w)+1),n)
def seed(De,x,pa,pb,ua,ub):
    D_.setp(De,x,1e-12);o=D_.triple(pa,pb,ua*De,ub*De,45);tr=D_.traj(o[0],o[2]);s=newgrid(De,.7,L=1e6,n=20);u,q=from_shoot(s,tr,De,x)
    r=.7;E=u[2][-1]/s.a;H=u[1][-1]/s.a**2;d=.25+(De*(De-3)-(q*E)**2/H)/H;s=s.solve(u,q,np.sqrt(max(d,1e-4)),'q',x*De)
    return s
def X(S): return np.array([np.log(S.u[0][-1]),S.nu,S.q/S.De,np.log(S.u[3][0])])
def run(S0,sgn,ds,out,De,nmax,numin=-.12,pmax=8,xmax=5,rlim=(1e-3,1e5),verb=1,gridkw={}):
    """pseudo-arclength in (ln r, nu, q/Delta)"""
    S=S0;T=np.array([sgn,0,0.,0]);old=None;h=ds/4;c=0
    while c<nmax:
        x0=X(S);r=np.exp(x0[0]+T[0]*h);s=newgrid(De,r,a=.15*min(1,max(r,.02))*min(1,.6/np.exp(x0[3])**1.),**gridkw);u=S.interp(s);q=S.q;nu=S.nu
        if old is not None:
            f=h/hold;u=u+f*(u-old.interp(s));q+=f*(q-old.q);nu+=f*(nu-old.nu)
        k=s.solve(u,q,nu,'arc',(T,[x0[0],x0[1],S.q,x0[3]],h),maxit=12)
        if k is None or (k.u[3]<-1e-9).any() or np.linalg.norm(X(k)-x0)>3*h:
            h/=2
            if h<1e-5: print('stuck',x0,None if k is None else X(k),flush=True);return S
            continue
        T=X(k)-x0;T/=np.linalg.norm(T);old=S;hold=h;S=k;h=min(ds,h*1.4);c+=1;i=k.info();i['N']=k.N;out.append({a:float(b) for a,b in i.items()})
        if verb: print('r=%.8f x=%.10f nu=%+.6f phi0=%.9f u=%.8f phimax=%.5f con=%.0e N=%d'%(i['r'],i['x'],i['nu'],i['phi0'],i['u'],i['phimax'],i['con'],k.N),flush=True)
        if i['phi0']>pmax or i['nu']<numin or i['x']>xmax or not rlim[0]<i['r']<rlim[1]: return S
    return S
if __name__=='__main__':
    De=float(sys.argv[1]);x,pa,pb,ua,ub=map(float,sys.argv[2:7]);ds=float(sys.argv[7]);nm=int(sys.argv[8])
    S=seed(De,x,pa,pb,ua,ub);print(S and S.info(),flush=True)
    up=[S.info()];dn=[];run(S,1,ds,up,De,nm);print();run(S,-1,ds,dn,De,nm)
    pickle.dump(dn[::-1]+up,open('cont_%g.pkl'%De,'wb'))
