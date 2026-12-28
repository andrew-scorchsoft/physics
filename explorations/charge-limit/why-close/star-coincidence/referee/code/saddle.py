from star import *
def at_e(s,u,p,w,e,it=30):
    # given p fixed, find w st e(p,w)=e
    for _ in range(it):
        u,T=s.solve(u,p,w);g=T[-1]
        dw=(e-u[-1])/g[1]
        if abs(dw)<1e-11:return u,T,w
        w+=np.clip(dw,-.2,.2)
    raise RuntimeError
def trace(s,e,p0=.05,ds=.05,nmax=200,out=None):
    w=s.De-1*p0**2
    u=s.guess(p0,e)
    # start by treating w unknown: seek
    u,T=s.solve(u,p0,w);
    u,T,w=at_e(s,u,p0,w,e)
    X=np.array([p0,w]);pts=[(X.copy(),u.copy(),T)];dirn=np.array([1.,0])
    while len(pts)<nmax:
        g=T[-1];t=np.array([-g[1],g[0]]);t/=np.linalg.norm(t)
        if t@dirn<0:t=-t
        Xn=X+ds*t;un=u+T@(ds*t)
        try:
            for _ in range(20):
                un,Tn=s.solve(un,*Xn);gn=Tn[-1];de=e-un[-1]
                st=gn*de/(gn@gn)
                if np.linalg.norm(st)<1e-9:break
                Xn=Xn+st;un=un+Tn@st
            else:raise RuntimeError
        except (RuntimeError,np.linalg.LinAlgError):
            ds/=2
            if ds<1e-4:break
            continue
        dirn=Xn-X;X,u,T=Xn,un,Tn;pts.append((X.copy(),u.copy(),T))
        if out:out(X,s.obs(u),T[-1])
    return pts
def saddle(s,u,X,h=1e-4,verbose=False,hist=False):
    X=np.array(X,float)
    for it in range(150):
        u,T=s.solve(u,*X);g=T[-1].copy()
        H=np.zeros((2,2))
        for i in range(2):
            E=np.zeros(2);E[i]=h*max(1,abs(X[i]))
            gp=s.solve(u+T@E,*(X+E))[1][-1];gm=s.solve(u-T@E,*(X-E))[1][-1]
            H[i]=(gp-gm)/2/E[i]
        dX=-np.linalg.solve(H,g)
        t=min(1,.15/np.max(np.abs(dX)));
        if verbose:print(it,X,u[-1]**2,g,np.linalg.det(H))
        X=X+t*dX;u=u+T@(t*dX)
        if np.max(np.abs(dX))<3e-8:break
    else:raise RuntimeError("saddle")
    u,T=s.solve(u,*X)
    return u,X,np.linalg.det(H),T[-1]
if __name__=="__main__":
    s=Star(4,4.,50)
    def pr(X,o,g):print("%.4f %.4f q=%.5f m=%.5f f0=%.5f |g|=%.4f"%(X[0],X[1],o['q'],o['m'],o['gtt0'],np.linalg.norm(g)),flush=True)
    pts=trace(s,np.sqrt(10.60),ds=.04,nmax=90,out=pr)
    i=min(range(5,len(pts)),key=lambda i:np.linalg.norm(pts[i][2][-1]))
    r=saddle(s,pts[i][1],pts[i][0],verbose=True)
    print(repr(r[0][-1]**2),r[1],r[2],s.obs(r[0]))
