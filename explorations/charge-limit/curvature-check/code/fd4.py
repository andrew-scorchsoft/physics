# brute force: 4D metric -> finite differences -> full Riemann R_abcd R^abcd. No use of the solver's curvature code.
import numpy as np, itertools, sys
def kret(met,p,h):
    "met(X)->4x4, coordinates p (4), 6th-order central differences"
    c1={1:3/4,2:-3/20,3:1/60};c2={0:-49/18,1:3/2,2:-3/20,3:1/90}
    n=4;g0=met(p);dg=np.zeros((n,n,n));dd=np.zeros((n,n,n,n));act=[i for i in range(n) if h[i]>0]
    e=np.eye(n)
    for i in act:
        for k,c in c1.items(): dg[i]+=c*(met(p+k*h[i]*e[i])-met(p-k*h[i]*e[i]))/h[i]
        dd[i,i]=c2[0]*g0/h[i]**2
        for k in(1,2,3): dd[i,i]+=c2[k]*(met(p+k*h[i]*e[i])+met(p-k*h[i]*e[i]))/h[i]**2
    for i,j in itertools.combinations(act,2):
        s=0
        for k,c in c1.items():
            for l,d in c1.items():
                for a,b in((1,1),(1,-1),(-1,1),(-1,-1)): s=s+a*b*c*d*met(p+a*k*h[i]*e[i]+b*l*h[j]*e[j])/(h[i]*h[j])
        dd[i,j]=s;dd[j,i]=s
    gi=np.linalg.inv(g0);low=.5*(np.einsum('bac->abc',dg)+np.einsum('cab->abc',dg)-dg) # Gamma_{a,bc}
    R=np.zeros((n,)*4)
    for a,b,c,d in itertools.product(range(n),repeat=4):
        R[a,b,c,d]=.5*(dd[b,c][a,d]+dd[a,d][b,c]-dd[a,c][b,d]-dd[b,d][a,c])+low[:,b,c]@gi@low[:,a,d]-low[:,b,d]@gi@low[:,a,c]
    U=np.einsum('abcd,ae,bf,cg,dh->efgh',R,gi,gi,gi,gi,optimize=True);Ric=np.einsum('abcd,ac->bd',R,gi)
    return np.sum(R*U),np.einsum('ab,ab',Ric,gi)
if __name__=='__main__':
    print('exact tests (t,r,theta,phi): RN-AdS, k=+1,0,-1, L=1')
    for k,m,Q in((1,.7,.4),(0,1.,.9),(-1,.2,.5)):
        f=lambda r:k+r*r-2*m/r+Q*Q/r**2
        S={1:np.sin,0:lambda t:t,-1:np.sinh}[k]
        met=lambda X:np.diag([-f(X[1]),1/f(X[1]),X[1]**2,(X[1]*S(X[2]))**2]);r=2.3
        ex=(2-4*m/r**3+6*Q*Q/r**4)**2+4*(2*r+2*m/r**2-2*Q*Q/r**3)**2/r**2+4*(f(r)-k)**2/r**4
        print(k,kret(met,np.array([0,r,.9,0.]),[0,.02,.02,0]),'formula',ex)
    from solL import *
    def bary(ax,inv,t):
        N=ax.N;j=np.arange(N+1);s=np.sin(np.pi*j/(2*N))**2;w=np.ones(N+1);w[0]=w[-1]=.5;w*=(-1.)**j;d=float(inv(LD(t)))-s
        if np.abs(d).min()<1e-14: v=np.zeros(N+1);v[np.abs(d).argmin()]=1;return v
        m=w/d;return m/m.sum()
    for fn in sys.argv[1:]:
        u,q,a,sp=load(fn);g=mk(*sp);U=u.astype(float).reshape(7,g.nx,g.ny);theory(2,1.,1.);R,K,x2=g.resid(u,q,a,True);K=K.astype(float).reshape(g.nx,g.ny)
        def met(X):
            x,y=X[1],X[2];q1,q2,q3,q4,q5=(np.einsum('i,fij,j->f',bary(g.X,g.invx,x),U,bary(g.Y,g.invy,y)))[:5]
            o=1/(1-x*x)**2;s=1-y*y;t=2-y*y;M=np.zeros((4,4));M[0,0]=-o*s*s*q1/(y*y*t);hx=4*o*q4/(2-x*x);b=q3/s
            M[1,1]=hx;M[1,2]=M[2,1]=hx*b;M[2,2]=hx*b*b+4*o*q2/(y*y*s*s*t*t);M[3,3]=o*x*x*(2-x*x)*q5;return M
        print(fn,'q',q,'a',a);w=g.X.x[1:3].astype(float)**2
        for x,y in((.02,.722),(.05,.70),(.05,.722),(.05,.75),(.1,.722),(.3,.6),(.6,.4)):
            ks=bary(g.X,g.invx,x)[1:-1]@K[1:-1]@bary(g.Y,g.invy,y) if 0 else None
            r=[kret(met,np.array([0,x,y,0.]),[0,hh,hh,0]) for hh in(.006,.005)]
            # solver K at the same point: evaluate its residual code on a grid shifted through interpolation of log K near
            from scipy.interpolate import RectBivariateSpline as RB
            sp_=RB(g.X.x[1:-1].astype(float)**2,g.Y.x[1:-1].astype(float),np.log(K[1:-1,1:-1]))
            print((x,y),'brute K %.3f (h=.012) %.3f (h=.008), R %.4f'%(r[0][0],r[1][0],r[1][1]),'solver %.3f'%np.exp(sp_(x*x,y)[0,0]))
