from core import *
def safe(b,up,kap):
    """cancellation-free elimination (series/parallel springs). Lumped mass, trapezoid."""
    l,u,c,D,R,f,n=[b[z] for z in 'l u c D R f n'.split()];k=n-1;h=np.diff(l)
    m=lambda y:.5*(y[1:]+y[:-1])
    du=np.diff(u); dK=np.diff(b['logK']); s=m(2*u*c)*np.where(True,m(f)/m(R),0)/h
    dM=m(c)*du-2*m(u*D)*h+m(D)*dK; dE=np.diff(c*(k+u)+D); dM=np.where(np.abs(dM)>1e-8,dE,dM); g=np.zeros(len(l)); g[:-1]-=dM/2; g[1:]-=dM/2
    # left tail M(l0)-kH : = c u + (c k + D - kH) ; kc+D-kH=-int cwu ~ -D u/(k+2 delta)small -> kept as c*u-D*u/(k)*O(1) (upper estimate harmless)
    g[0]-=c[0]*u[0]-D[0]*u[0]/k
    v=np.zeros(len(l)); v[-1]+=D[-1]; w=k*D; v[:-1]-=w[:-1]*h/2; v[1:]-=w[1:]*h/2
    q=m(D+u*b['S']); v[:-1]+=q; v[1:]-=q; v[0]-=D[0]
    e=g[0];y=v[0];con=0.;ok=True
    s=s.tolist();g=g.tolist();v=v.tolist();e=float(e);y=float(y)
    for i in range(len(s)):
        t=s[i]+e
        if t<=0: return 1,0.
        con+=y*y/t; r=s[i]/t; e=e*r+g[i+1]; y=y*r+v[i+1]
    if e<=0: return 1,0.
    return 0,con+y*y/e
def analyse(l,u,up,logK,kap,a,n):
    b=solve(l,u,logK,a,n);b['logK']=logK;neg,q=safe(b,up,kap);d=n+1;h1=b['H']-1;F=h1-q/n
    return dict(neg=neg,F=F,det=F-h1**2/(n*b['H']),ratio=b['delta']/d,b=b)
