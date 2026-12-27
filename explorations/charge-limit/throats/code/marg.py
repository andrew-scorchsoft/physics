# marginal-throat family (nu=0, log mode allowed); starts from the end of the nu>0 family
import pickle,sys;from cont import *
def runm(S0,sgn,ds,out,De,n,rlim=(5e-3,1e4),pmax=3,verb=1,L=1e10):
    S=S0;T=np.array([sgn,0,0,0.]);old=None;h=ds/4;c=0
    while c<n:
        x0=X(S);r=np.exp(x0[0]+T[0]*h);s=newgrid(De,r,a=.15*min(1,max(r,.02))*min(1,.6/np.exp(x0[3])),L=L);s.free=True;u=S.interp(s);q=S.q
        if old is not None: f=h/hold;u=u+f*(u-old.interp(s));q+=f*(q-old.q)
        k=s.solve(u,q,0.,'arc',(T,[x0[0],0.,S.q,x0[3]],h),maxit=14)
        if k is None or (k.u[3]<-1e-9).any() or np.linalg.norm(X(k)-x0)>3*h:
            h/=2
            if h<1e-5: print('stuck',x0);return S
            continue
        T=X(k)-x0;T/=np.linalg.norm(T);old=S;hold=h;S=k;h=min(ds,h*1.4);c+=1;i=k.info();i['DC']=k.DC();out.append({a:float(b) for a,b in i.items()})
        if verb: print('r=%.8f x=%.10f D/C=%+.6f phi0=%.8f u=%.8f phimax=%.4f con=%.0e'%(i['r'],i['x'],i['DC'],i['phi0'],i['u'],i['phimax'],i['con']),flush=True)
        if i['phi0']>pmax or not rlim[0]<i['r']<rlim[1]: return S
    return S
def start(De):
    import pickle; o=pickle.load(open('nu0_%s.pkl'%(12 if De>=8 else 2),'rb'));S=o[De];S.free=True;return S
if __name__=='__main__':
    De=float(sys.argv[1]);S=start(De);up=[];dn=[];runm(S,1,float(sys.argv[2]),up,De,int(sys.argv[3]));print();runm(S,-1,float(sys.argv[2]),dn,De,int(sys.argv[3]),pmax=float(sys.argv[4]))
    pickle.dump(dn[::-1]+up,open('marg_%g.pkl'%De,'wb'))
