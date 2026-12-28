# physical infinite-throat family at one Delta: fast fall-off (nu>0) where it exists, else marginal nu=0 with log slope>0.
import sys;from marg2 import *
def sl(k): return ((k.D1@k.u[3])[-1]/k.u[3][-1]+.5)
def grid(De,r,p0,typ):
    s=newgrid(De,r,a=.15*min(1,max(r,.02))*min(1,.6/p0),L=1e14 if typ=='m' else 1e10);s.free=typ=='m';return s
def march(S,De,sgn,ds,n,typ,pmax=1.35,rmax=8):
    T=np.array([sgn,0,0,0.]);old=None;h=ds/4;pts=[];c=0;hold=1
    while c<n:
        x0=X(S);s=grid(De,np.exp(x0[0]+T[0]*h),np.exp(x0[3]),typ);u=S.interp(s);q=S.q;nu=S.nu if typ=='f' else 0.
        if old is not None: f=h/hold;u=u+f*(u-old.interp(s));q+=f*(q-old.q);nu+=f*(nu-old.nu)
        k=s.solve(u,q,nu if typ=='f' else 0.,'arc',(T,[x0[0],S.nu if typ=='f' else 0.,S.q,x0[3]],h),maxit=14)
        if k is None or (k.u[3]<-1e-9).any() or np.linalg.norm(X(k)-x0)>3*h:
            h/=2
            if h<1e-4: print('stuck',x0);return pts
            continue
        bad=(k.nu<0) if typ=='f' else (sl(k)<0)
        if bad: # locate the switching point nu=0, D=0 exactly, then change type
            s=grid(De,k.u[0][-1],k.u[3][0],'f');z=s.solve(k.interp(s),k.q,0.,'nu',0.,maxit=25)
            typ='m' if typ=='f' else 'f';i=z.info();print('SWITCH to',typ,'x=%.8f r=%.8f phi0=%.8f'%(i['x'],i['r'],i['phi0']));pts.append(('S',z))
            T=X(k)-x0;T[1]=0;T/=np.linalg.norm(T);old=None;S=z;h=ds/8;continue
        T=X(k)-x0;T/=np.linalg.norm(T);old=S;hold=h;S=k;h=min(ds,h*1.4);c+=1;pts.append((typ,k))
        if k.u[3][0]>pmax or k.u[0][-1]>rmax: return pts
    return pts
def solve_at(k,typ,De,mode,val):
    s=grid(De,k.u[0][-1],k.u[3][0],typ);return s.solve(k.interp(s),k.q,k.nu if typ=='f' else 0.,mode,val,maxit=25)
def fold(tri,De):
    """extremum of x in phi0 near the middle point"""
    (ta,a),(tb,b),(tc,c)=tri;from scipy.optimize import minimize_scalar
    sg=1 if b.q<a.q else -1
    f=lambda p:sg*solve_at(b,tb,De,'phi0',p).q
    m=minimize_scalar(f,bounds=sorted((a.u[3][0],c.u[3][0])),method='bounded',options=dict(xatol=1e-7));return solve_at(b,tb,De,'phi0',m.x)
if __name__=='__main__':
    De=float(sys.argv[1]);S=goto(start(8.),8.,De,1.3,L=1e14)
    up=march(S,De,1,.15,40,'m');dn=march(S,De,-1,.06,90,'m')
    fam=[p for p in up[::-1]]+[('m',S)]+dn
    nm=[p for p in dn if p[0]!='S'];q=[p[1].q for p in nm]
    for j in range(1,len(q)-1):
        if (q[j]-q[j-1])*(q[j+1]-q[j])<0 and nm[j-1][0]==nm[j][0]==nm[j+1][0]:
            z=fold(nm[j-1:j+2],De);i=z.info();print('FOLD type',nm[j][0],'x=%.8f r=%.8f phi0=%.6f nu=%.5f con=%.0e'%(i['x'],i['r'],i['phi0'],i['nu'],i['con']),flush=True)
    i=nm[-1][1].info();print('last x=%.6f r=%.6f phi0=%.4f con=%.0e'%(i['x'],i['r'],i['phi0'],i['con']))
    pickle.dump([(t,k.info(),sl(k)) for t,k in fam],open('full_%g.pkl'%De,'wb'))
    print('x_inf=%.8f'%np.sqrt(2-6/De+3/De**2))
    ks=[p for p in fam if p[0]!='S']
    for x in [float(v) for v in sys.argv[2:]]:
        for (ta,a),(tb,b) in zip(ks[:-1],ks[1:]):
            if (a.q/De-x)*(b.q/De-x)<=0:
                try:
                    w=a if abs(a.q-x*De)<abs(b.q-x*De) else b;t=ta if w is a else tb
                    if ta!=tb:
                        z=[p[1] for p in fam if p[0]=='S'];z=min(z,key=lambda k:abs(k.q-(a.q+b.q)/2));t=ta if (a.q-x*De)*(z.q-x*De)<=0 else tb
                    z=solve_at(w,t,De,'q',x*De);i=z.info()
                    print('x=%.4f %s r=%.8f phi0=%.8f u=%.6f nu=%.5f sl=%.3f con=%.0e'%(x,t,i['r'],i['phi0'],i['u'],i['nu'],sl(z),i['con']),flush=True)
                except Exception as e: print(x,'err',e)
