# point charge exact: ds2=y^2(-rho^2dt^2+drho^2/rho^2)+dy^2/f+f dphi^2, A=Q rho dt. f=y^2-1-2m/y-Q^2/y^2, f'(y0)=2
import numpy as np, scipy.linalg as sl, sympy as sp
# verify Einstein eqs symbolically
t,r,y,ph,m,Q=sp.symbols('t r y ph m Q',positive=True); x=[t,r,y,ph]
f=y**2-1-2*m/y-Q**2/y**2
g=sp.diag(-y**2*r**2,y**2/r**2,1/f,f); gi=g.inv()
G=[[[sum(gi[a,d]*(sp.diff(g[d,b],x[c])+sp.diff(g[d,c],x[b])-sp.diff(g[b,c],x[d])) for d in range(4))/2 for c in range(4)] for b in range(4)] for a in range(4)]
Ric=lambda b,c: sum(sp.diff(G[a][b][c],x[a])-sp.diff(G[a][b][a],x[c])+sum(G[a][a][d]*G[d][b][c]-G[a][c][d]*G[d][b][a] for d in range(4)) for a in range(4))
F=sp.zeros(4); F[1,0]=Q; F[0,1]=-Q
F2=sum(gi[a,a]*gi[b,b]*F[a,b]**2 for a in range(4) for b in range(4))
print([sp.simplify(Ric(b,b)+3*g[b,b]-2*(sum(gi[a,a]*F[b,a]**2 for a in range(4))-g[b,b]*F2/4)) for b in range(4)])
def thr(Del,y0=2/3.,Q=None,N=60):
    Q=y0 if Q is None else Q
    m=(y0**2-1-Q**2/y0**2)*y0/2
    # x=y0/y in (0,1]; g=x^Del * xi
    j=np.arange(N+1); xx=np.cos(np.pi*j/N); w=np.ones(N+1);w[0]=w[-1]=.5;w*=(-1.)**j
    X=xx[:,None]-xx[None,:]+np.eye(N+1);D=(w[None]/w[:,None])/X;D-=np.diag(np.diag(D));D-=np.diag(D.sum(1))
    x=(1+xx)/2;D*=2
    y=lambda x:y0/x
    # (1/y^2)(y^2 f g')' -(1/4)/y^2 g + q^2Q^2/y^2 g - m2 g=0 ; d/dy=-(x^2/y0)d/dx
    # y^2f/y^4: h=f/y^2 =1 -x^2/y0^2 -2m x^3/y0^3 -Q^2x^4/y0^4
    h=1-x**2/y0**2-2*m*x**3/y0**3-Q**2*x**4/y0**4; hp=-2*x/y0**2-6*m*x**2/y0**3-4*Q**2*x**3/y0**4
    # (1/y^2)d_y(y^4 h g_y) = x^4 d_x( x^-2 h g_x)... : y^4 g_y=-(y0^3/x^2) g_x ; -> x^2/y0^2 * -(x^2/y0)*d_x(-(y0^3/x^2) h g_x)= x^4 d_x(h g_x/x^2)
    # = x^2 h g''+ (x^2 h' -2x h) g'
    s=Del
    # g=x^s xi: x^2 h(xi''+2s/x xi'+s(s-1)/x^2 xi)+(x^2h'-2xh)(xi'+s/x xi) ; divide by x
    M=np.diag(x*h)@D@D+np.diag(2*s*h+x*hp-2*h)@D
    c=(s*(s-1)*(h-1)-2*s*(h-1))/np.where(x>0,x,1)+s*hp-0.25*x/y0**2   # s(s-1)-2s-m2=0
    c=np.where(x>0,c,0.)
    M+=np.diag(c); B=np.diag(Q**2*x/y0**2)
    w=sl.eigvals(np.linalg.solve(M,-B)); w=w[abs(w.imag)<1e-9].real; return 1/np.sqrt(w.max())
st={2:1.1220347,4:1.0335338,5:1.0228507,6:1.0169304,7:1.0132706}
for D in (2,4,5,6,7): q=thr(D); print(D,q/D,thr(D,N=40)/D,'product',q/D*st[D])
