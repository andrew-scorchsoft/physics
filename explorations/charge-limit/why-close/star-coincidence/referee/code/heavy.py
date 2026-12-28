from saddle import *
class Heavy:
    """reduced heavy-limit system, U(0)=1; unknown s,U,Lam,c"""
    De=0.
    def __init__(s,d,N=90,L=20.,A=2.):
        s.d=d;z,Dz=cheb(N,1.);b=np.arcsinh(L/A)
        s.x=A*np.sinh(b*z);j=A*b*np.cosh(b*z)
        s.D=Dz/j[:,None];s.D2=s.D@s.D;s.n=N+1;s.N=N
    def loc(s,p,p1,p2,U,U1,U2,Q,Q1,Q2,c):
        d=s.d;n=d-2;x=s.x;ka=2*n/(n+1)
        a=U**(2/n);dd=d+2*c
        R1=x*p2+(d-1)*p1+x*p*(dd*a+Q*a*U)
        R2=x*U2+(d-1)*U1+x*ka*p**2*a*U
        R3=x*Q2+(d-1)*Q1+x*ka*(d*(d-1)/n*a/U+2/n*dd*p**2*a/U+(1+2/n)*Q*p**2*a)
        return R1,R2,R3
    def FJ(s,u,p0,w0):
        n=s.n;f=[u[i*n:(i+1)*n] for i in range(3)];a=[]
        for v in f:a+=[v,s.D@v,s.D2@v]
        a.append(u[-1]);F=np.concatenate(s.loc(*a)+(np.zeros(1),))
        J=np.zeros((3*n+1,3*n+1));O=[np.eye(n),s.D,s.D2];h=1e-30
        for i in range(10):
            b=list(a);b[i]=b[i]+1j*h
            R=[np.imag(r)/h for r in s.loc(*b)]
            for r in range(3):
                if i==9:J[r*n:(r+1)*n,-1]=R[r]
                else:J[r*n:(r+1)*n,(i//3)*n:(i//3+1)*n]+=np.broadcast_to(R[r],(n,))[:,None]*O[i%3]
        def bc(row,col,val):
            F[row]=u[col]-val;J[row]=0;J[row,col]=1
        bc(n-1,n-1,0.);bc(2*n-1,n,1.);bc(3*n-1,2*n,w0);bc(3*n,0,p0)
        return F,J
    def solve(s,u,p0,w0,tol=3e-10,itmax=40):
        for it in range(itmax):
            F,J=s.FJ(u,p0,w0);sc=1/np.abs(J).max(1)
            du=np.linalg.solve(J*sc[:,None],-F*sc)
            e=np.max(np.abs(du)/(1+np.abs(u)));t=min(1.,.5/e);u=u+t*du
            if e<tol and t==1:break
        else:raise RuntimeError("noconv %g"%e)
        F,J=s.FJ(u,p0,w0);sc=1/np.abs(J).max(1)
        B=np.zeros((len(u),2));B[-1,0]=1;B[3*s.n-1,1]=1
        return u,np.linalg.solve(J*sc[:,None],B*sc[:,None])
    def guess(s,p0,e):
        n=s.n;return np.concatenate([p0*np.exp(-s.x**2/2),np.ones(n),-s.x**2-2*e,[e]])
    def obs(s,u):
        n=s.n;U=u[n:2*n];x=s.x[-1];d=s.d;U1=(s.D@U)[-1]
        M=-U1*x**(d-1)/(d-2);Ui=U[-1]+U1*x/(d-2)   # U=Ui+M/x^(d-2)
        return dict(c=u[-1],Uinf=Ui,f0=Ui**2)   # gtt(0)/gtt(inf)=(1/1)^2 /(1/Ui)^2
def findc(d,N,L,A,cs,ds=.05,nmax=150,vb=False):
    s=Heavy(d,N,L,A)
    out=(lambda X,o,g:print("%.4f %.4f Uinf=%.5f |g|=%.4f"%(X[0],X[1],o['Uinf'],np.linalg.norm(g)))) if vb else None
    p0=.15;w=-2*cs-.0*p0**2
    u=s.guess(p0,cs);u,T=s.solve(u,p0,w);u,T,w=at_e(s,u,p0,w,cs)
    X=np.array([p0,w]);best=None;dirn=np.array([1.,0]);G=[]
    P=[]
    for i in range(nmax):
        g=T[-1];t=np.array([-g[1],g[0]]);t/=np.linalg.norm(t);t=t if t@dirn>0 else -t
        Xn=X+ds*t;un=u+T@(ds*t)
        for _ in range(20):
            un,Tn=s.solve(un,*Xn);gn=Tn[-1];st=gn*(cs-un[-1])/(gn@gn)
            if np.linalg.norm(st)<1e-9:break
            Xn=Xn+st;un=un+Tn@st
        dirn=Xn-X;X,u,T=Xn,un,Tn;P.append((X,u,np.linalg.norm(T[-1])))
        if out:out(X,s.obs(u),T[-1])
        if len(P)>8 and P[-1][2]>P[-2][2]<P[-3][2]:break
    X,u,_=P[-2]
    u,X,det,g=saddle(s,u,X,verbose=vb);return s,u,X,det
if __name__=="__main__":
    import sys
    s,u,X,det=findc(4,90,20.,2.,-.09,vb=True);print("AdS5 c=",u[-1],X,det,s.obs(u))
    for N,L,A in((120,20.,2.),(110,26.,3.)):
        s,u,X,det=findc(4,N,L,A,-.09);print("AdS5 c=",u[-1],X,det,s.obs(u))
