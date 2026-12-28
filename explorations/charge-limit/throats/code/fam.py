# whole family at one Delta, starting from a pickled solution (homotopy in Delta at fixed phi0)
import pickle,sys;from cont import *
def tomode(S,De,d1,st=.25):
    S0=S;p0=S.u[3][0];old=None;h=st;sg=np.sign(d1-De)
    while sg*(d1-De)>1e-9:
        d=De+sg*min(h,sg*(d1-De));r=S.u[0][-1];s=newgrid(d,r);u=S.interp(s);x=S.q/S.De;nu=S.nu
        if old is not None: f=(d-De)/(De-old.De);u+=f*(u-old.interp(s));x+=f*(x-old.q/old.De);nu+=f*(nu-old.nu)
        k=s.solve(u,x*d,nu,'phi0',p0,maxit=12)
        if k is None or (k.u[3]<-1e-9).any():
            h/=2
            if h<1e-3: print('stuck',De,X(S));return S
            continue
        old,S,De=S,k,d;h=min(h*1.4,st)
    return S
if __name__=='__main__':
    De=float(sys.argv[1]);ds=float(sys.argv[2]);n=int(sys.argv[3]);numin=float(sys.argv[4]);pmax=float(sys.argv[5]);nm=.25 if len(sys.argv)<7 else float(sys.argv[6])
    S=seed(8.,1.02,.25,.36,.75,.95)
    P=float(sys.argv[7]);
    while S.u[3][0]<P-1e-9: p=min(P,S.u[3][0]*1.04);k=newgrid(8.,.5);S=k.solve(S.interp(k),S.q,S.nu,'phi0',p)
    S=tomode(S,8.,De,nm);print(S.info())
    if S.De!=De: sys.exit()
    up=[{k:float(v) for k,v in S.info().items()}];dn=[];run(S,1,ds,up,De,n,numin=numin,pmax=pmax);print();run(S,-1,ds,dn,De,n,numin=numin,pmax=pmax)
    pickle.dump(dn[::-1]+up,open('fam_%g.pkl'%De,'wb'))
