"""Checks for referee-2-maximum.md. Needs numpy, scipy and sympy. One core, under half a minute.
1  Rebuilding a transverse-traceless field from two scalars (exact).
2  A conformally coupled scalar wave that beats the vacuum if the Wald term is left out (exact).
3  One l = 2 channel on a radial lattice, from the global vacuum: Delta S_out against Delta<K>, waves that don't vanish at the edge.
4  Random squeezes of modes that reach across the edge: the sign of Delta S at fixed V4.
5  Finite-mode algebras inside the ball: K_n rises to K and S_rel,n to S_rel.
6  Fixed V3: Theorem 2's formula, and the largest gain S_rel(vac || thermal state of Q)."""
import numpy as np, scipy.linalg as sl, sympy as sp
from scipy.interpolate import CubicSpline

def part1():
    x=sp.symbols('x y z',real=True); I=range(3); d=sp.diff; e=sp.LeviCivita
    ell=lambda i,f: sum(e(i,a,b)*x[a]*d(f,x[b]) for a in I for b in I if e(i,a,b))
    def T(P):
        f=2*P+sum(a*d(P,a) for a in x); g=sum(d(P,a,2) for a in x)
        t=[[ell(i,d(f,x[j]))-x[i]*ell(j,g) for j in I] for i in I]
        return [[sp.expand(t[i][j]+t[j][i]) for j in I] for i in I]
    curl=lambda t: [[sp.expand(sum(e(i,a,b)*d(t[b][j],x[a]) for a in I for b in I if e(i,a,b))) for j in I] for i in I]
    xx=lambda t: sp.expand(sum(x[i]*x[j]*t[i][j] for i in I for j in I))
    TT=lambda t: all(sp.expand(sum(d(t[i][j],x[j]) for j in I))==0 for i in I) and sp.expand(sum(t[i][i] for i in I))==0 and all(sp.expand(t[i][j]-t[j][i])==0 for i in I for j in I)
    X,Y,Z=x; q=X**4-6*X**2*Y**2+Y**4
    for l,H in {2:X*Y,3:X*Y*Z,4:q,5:Z*q}.items():
        for n in range(3):
            P=sp.expand(H*(X*X+Y*Y+Z*Z)**n); t=T(P); c=curl(t)
            assert TT(t) and TT(c) and xx(t)==0 and xx(curl(c))==0 and sp.expand(xx(c)+(l-1)*l*(l+1)*(l+2)*P)==0
    print('1  T[Psi] and curl T[Psi] are TT, xxT = 0, xx curl T = -(l-1)l(l+1)(l+2) Psi: exact for l=2..5, times 1, r^2, r^4')

def part2():
    r=sp.symbols('r',positive=True); b=(1-r**2)/2; I=lambda f: sp.integrate(sp.expand(f),(r,0,1))
    print('2  scalar wave phi=r^k, R=1: K, Delta S without the Wald term, Wald term')
    for k in (0,2,4,20):
        f=r**k; K=2*sp.pi*I(4*sp.pi*r**2*b*sp.diff(f,r)**2/2)+sp.pi*I(4*sp.pi*r**2*f**2)
        lap=sp.diff(r**2*sp.diff(f**2,r),r)/r**2; Kimp=2*sp.pi*I(4*sp.pi*r**2*b*(sp.diff(f,r)**2/2-lap/6))
        assert sp.simplify(K-Kimp-4*sp.pi**2/3)==0
        print('     k=%d:'%k,K,sp.simplify(-Kimp),-4*sp.pi**2/3)

def S(X,P):
    L=np.linalg.cholesky(X); nu=np.sqrt(np.maximum(np.linalg.eigvalsh(L.T@P@L),.25)); y=np.maximum(nu-.5,1e-300)
    return np.sum((nu+.5)*np.log(nu+.5)-y*np.log(y))
def vac(l,n,N):
    """Vacuum <phi phi>, <pi pi> on sites 1..n of a chain of N sites, spacing 1. The ball's edge is R=n+1/2."""
    r=np.arange(1,N+1.); d=((r+.5)**2+(r-.5)**2)/r**2+l*(l+1)/r**2; d[0]=1.5**2+l*(l+1)
    w,U=sl.eigh_tridiagonal(d,-(r[:-1]+.5)**2/(r[:-1]*r[1:])); w=np.sqrt(w); U=U[:n]
    return (U/(2*w))@U.T,(U*(w/2))@U.T,r[:n]
def kmat(l,n):
    """Continuum K = 2 pi int beta (pi^2+phi'^2+lambda phi^2/r^2)/2 put on the lattice. phi'^2 = r^2((phi/r)')^2+(phi^2/r)', hence 1/R."""
    r=np.arange(1,n+1.); R=n+.5; rh=r+.5; b=lambda x:(R*R-x*x)/(2*R)
    bb=b(rh)*rh**2; bb[-1]=0; d=l*(l+1)*b(r)/r**2+bb/r**2+1/R; d[1:]+=bb[:-1]/r[1:]**2; e=-bb[:-1]/(r[:-1]*r[1:])
    return np.pi*(np.diag(d)+np.diag(e,1)+np.diag(e,-1)),np.pi*np.diag(b(r))
def Kc(l,R,u=None,p=None):
    x=(np.arange(40000)+.5)/40000*R; b=(R*R-x*x)/(2*R); t=0*x; h=1e-4*R
    if u: t+=((u(x+h)-u(x-h))/(2*h))**2+l*(l+1)*u(x)**2/x**2
    if p: t+=p(x)**2
    return np.pi*np.sum(b*t)*R/40000

def part3():
    l=2; print('3  Delta S_out / Delta<K> for the noise state w = c u(x)u(y), u=(r/R)^3, which is 1 at the edge')
    for n in (40,160,320):
        X,P,r=vac(l,n,6*n); R=n+.5; u=lambda x:(x/R)**3; v=u(r); S0=S(X,P); a=Kc(l,R,u=u); b=Kc(l,R,p=lambda x:u(x)/R)
        print('     %d sites: S_vac %.4f;'%(n,S0),'; '.join('c=%g: field %.4f, momentum %.4f'%(c,(S(X+c*np.outer(v,v),P)-S0)/c/a,(S(X,P+c*np.outer(v,v)/R**2)-S0)/c/b) for c in (1,1e-2,1e-5)))

def part4():
    l=2; print('4  60 random squeezes across the edge, l=2: Delta S = Delta S_out - Delta<K>')
    for n in (60,120,240):
        rng=np.random.default_rng(1); N=4*n; R=n+.5; X,P,r=vac(l,N,N); KX,KP=kmat(l,n); X0,P0=X[:n,:n],P[:n,:n]; S0=S(X0,P0); res=[]
        for _ in range(60):
            f,g=((r/R)**3*np.exp(-(r/R)**2*rng.uniform(.5,3))*np.polyval(rng.normal(size=4),r/R) for _ in 'ab')
            f=f/np.sqrt(f@f); g=g/(g@f) if abs(g@f)>.2*np.sqrt(g@g) else f
            eta=np.expm1(rng.normal()*10**rng.uniform(-3,0)); M=np.eye(N)+eta*np.outer(g,f); W=np.eye(N)-eta/(1+eta)*np.outer(f,g)
            X1=(M@X@M.T)[:n,:n]; P1=(W@P@W.T)[:n,:n]; dK=np.sum(KX*(X1-X0))+np.sum(KP*(P1-P0)); dS=S(X1,P1)-S0; res.append((dS-dK,dK,dS))
        q=np.array(res); print('     %d sites: Delta S from %.3g to %.1e; Delta<K> from %.3g to %.3g; Delta S_out from %.3g to %.3g'%(n,q[:,0].min(),q[:,0].max(),q[:,1].min(),q[:,1].max(),q[:,2].min(),q[:,2].max()))

def part5():
    l,n,c=2,400,.3; X,P,r=vac(l,n,5*n); R=n+.5; u=lambda x:(x/R)**3; v=u(r); s=2*np.arctanh(r/R); ds=2*R/(R*R-r*r)
    a=Kc(l,R,u=u); b=Kc(l,R,p=lambda x:u(x)/R); print('5  same u, nested algebras of m modes (hat functions in s)')
    for m in (4,8,16):
        kn=np.linspace(0,6.5,m+1); F=np.array([np.interp(s,kn[i-1:i+2],[0,1,0]) if i<m else np.interp(s,kn[i-1:],[0,1]) for i in range(1,m+1)]).T
        A=F*ds[:,None]; G=np.linalg.inv(F.T@A); Xn=A.T@X@A; Pn=G@(F.T@P@F)@G; un=A.T@v; pn=G@(F.T@v)/R
        L=np.linalg.cholesky(Xn); w,O=np.linalg.eigh(L.T@Pn@L); nu=np.sqrt(w); f=np.log((nu+.5)/(nu-.5))
        kx=.5*np.sum(nu*f*(O.T@np.linalg.solve(L,un))**2); kp=.5*np.sum(f/nu*((L@O).T@pn)**2); dS=S(Xn+c*np.outer(un,un),Pn)-S(Xn,Pn)
        print('     m=%2d: K_n/K = %.4f (field), %.4f (momentum); noise c=%.1f: Delta S_n = %.5f, S_rel,n = %.5f'%(m,kx/a,kp/b,c,dS,c*kx-dS))
    dS=S(X+c*np.outer(v,v),P)-S(X,P); print('     whole ball:                                       Delta S_out = %.5f, S_rel = %.5f'%(dS,c*a-dS))

def ops(l,L,m):
    h=L/m; s=(np.arange(m)+.5)*h; d=2/h**2+l*(l+1)/np.sinh(s)**2; d[-1]-=1/h**2; return s,h,d,-np.ones(m-1)/h**2,1/(1+np.cosh(s))
def gain(l,L=16.,m=1200):
    s,h,d,e,V=ops(l,L,m); a,U=sl.eigh_tridiagonal(d,e); a=np.sqrt(a); b=np.sqrt(sl.eigh_tridiagonal(d+V,e,eigvals_only=True))
    F=lambda w: np.sum(np.log(-np.expm1(-2*np.pi*w))+np.pi*w)
    return np.pi*np.sum((V@U**2)/np.tanh(np.pi*a)/(2*a))-F(b)+F(a)
def part6():
    print('6  fixed V3, magnetic l=2: squeeze inside the ball')
    l,n=2,300; X,P,r=vac(l,n,6*n); R=n+.5; S0=S(X,P); KX,KP=kmat(l,n); KQ=KX+np.pi/R*np.eye(n)
    s,h,d,e,V=ops(l,12.,1500); a,U=sl.eigh_tridiagonal(d,e); a=np.sqrt(a); C=(U/(np.tanh(np.pi*a)*2*a))@U.T; AC=(U*(a/np.tanh(np.pi*a)/2))@U.T; A=np.diag(d)+np.diag(e,1)+np.diag(e,-1)
    bump=lambda s: np.where(abs(s-1.5)<1.2,np.exp(-1/np.maximum(1-((s-1.5)/1.2)**2,1e-9)),0)
    f=bump(s); f/=np.sqrt(f@f); be=(R*R-r*r)/(2*R); F=bump(2*np.arctanh(r/R)); F/=np.sqrt(np.sum(F**2/be))
    for eps in (-.1,-.02,.02,.1):
        t=np.expm1(eps); thm=np.pi*(-2*t*(V*f)@C@f-t*t*(f@A@f+f@(V*f))*(f@C@f)-((1+t)**-2-1+2*t)*(f@AC@f))
        M=np.eye(n)+t*np.outer(F,F/be); W=np.eye(n)-t/(1+t)*np.outer(F/be,F); X1=M@X@M.T; P1=W@P@W.T
        k=np.sum(KP*(P1-P)); print('     eps=%5.2f: Theorem 2 %.6f; -Delta<Q> on the lattice %.6f; Delta S_out %.0e; at fixed V4 %.6f'%(eps,thm,-np.sum(KQ*(X1-X))-k,S(X1,P1)-S0,-np.sum(KX*(X1-X))-k))
    ls=np.unique(np.round(np.geomspace(2,200,14)).astype(int)); g=[gain(l) for l in ls]; al=np.arange(2,201)
    print('     largest gain S_rel(vac||thermal state of Q): l=2 %.5f per mode; all magnetic modes up to l=200: %.2f'%(g[0],np.sum((2*al+1)*np.exp(CubicSpline(np.log(ls),np.log(g))(np.log(al))))))
for p in (part1,part2,part3,part4,part5,part6): p()
