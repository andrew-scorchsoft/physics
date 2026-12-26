from fail import *
def run(C,z,th,k,s,mode,xmax=5): # mode costates: returns t,U, LA, LJ (LJ from scaled gradient (-th E^2,0,g th(1-th)/z,1))
    E=1/(1-2*C); g=C*E; X=th*g; f=np.array(f_(C,0,z,X,k))
    GA=np.array([1.,0,0,0]); GJ=np.array([-th*E*E,0,g*th*(1-th)/z,1.])
    for G in (GA,GJ): G[1]=-(G@f)/f[1]
    def rh(t,u):
        a=u[:4];JT=np.array(j_(*a,k)).T; return np.r_[-np.array(f_(*a,k)),JT@u[4:8],JT@u[8:12]]
    e1=lambda t,u:u[0]-u[2]/3; e2=lambda t,u:u[3]-max(3*s,3); e1.terminal=True; e2.terminal=True
    S=solve_ivp(rh,(0,xmax),np.r_[C,0,z,X,GA,GJ],method='DOP853',rtol=1e-10,atol=1e-12,events=[e1,e2])
    t=S.t;V,Y,Z,XX=S.y[:4];f=np.sqrt(1-2*V);gg=(V+Y)/f**2;W=Y+Z
    n=np.where((Z>3*V*(1+1e-7))|(XX>np.maximum(3*s,gg)+1e-7)|(Y*(1-f)>V*(3*f-1)))[0]; ex=len(n)>0; n=n[0] if ex else len(t)
    c=XX*(gg-XX)/(W*gg)
    return t[:n],S.y[:,:n],(S.y[6]-c*S.y[7])[:n],(S.y[10]-c*S.y[11])[:n],ex or S.status==1
if __name__=='__main__':
    s=float(sys.argv[1]);k=1/s;C0,kap,J1=map(float,sys.argv[2:5]);C1=C0-kap*J1; n=int(sys.argv[5])
    zz=lambda C:np.r_[.003,.03,np.linspace(.08,3*C*.998,n)]
    m=[]
    for C in np.r_[C0,C0+.002,C0+.006,C0+.015,.4,.444]:
        for z in zz(C):
            t,U,LA,LJ,ex=run(C,z,0,k,s,1); q=(LJ[1:]/t[1:]**2)[t[1:]>.02]
            if len(q): m.append((q.min()*z,C,z,t[-1],ex))
    m=np.array(m);print('I : min z*LJ/t^2',m[m[:,0].argmin()],'all exit',m[:,4].all(),'tmax',m[:,3].max())
    m=[]
    for z in zz(C0):
        for sg in np.linspace(0,1,9):
            th=sg*J1/(J1+z); J=z*th/(1-th); C=C0-kap*J
            if z>3*C: continue
            t,U,LA,LJ,ex=run(C,z,th,k,s,1); g0=C/(1-2*C)
            L=LA+kap*z/(g0*(1-th)**2)*LJ; q=(L[1:]/t[1:])
            if len(q): i=q.argmin(); m.append((q[i],J,z,t[1+i],t[-1],ex))
    m=np.array(m);print('II: min L/t [q,J,z,t,tend,ex]',m[m[:,0].argmin()],'all exit',m[:,5].all(),'tmax',m[:,4].max())
    m=[]
    for z in np.r_[.003,.03,np.linspace(.08,3*C1*.998,5*n)]:
        t,U,LA,LJ,ex=run(C1,z,J1/(J1+z),k,s,1); q=(LA[1:]/t[1:])
        if len(q): i=q.argmin(); m.append((q[i],z,t[1+i],t[-1],ex))
    m=np.array(m);print('III:min LA/t [q,z,t,tend,ex]',m[m[:,0].argmin()],'all exit',m[:,4].all(),'tmax',m[:,3].max())
