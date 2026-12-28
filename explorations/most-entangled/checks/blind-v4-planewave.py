"""Exact vacuum plane wave ds2=-2dudv-w^2(x^2-y^2)du^2+dx^2+dy^2, tips (u,v)=+-(a,a) on the axis, a=R/sqrt2. E^2=B^2=w^4/2.
Light cones: v=-a+[w cot(w(u+a)) x^2 + w coth(w(u+a)) y^2]/2 and mirror. Orders extracted by Richardson in w^4."""
from mpmath import mp,mpf,quad,sqrt,sin,sinh,cos,cot,coth,pi,diff,matrix,lu_solve
mp.dps=40; a=1/sqrt(mpf(2))   # R=1
c=lambda u,w:w*sin(2*a*w)/(sin(w*(a+u))*sin(w*(a-u)))
d=lambda u,w:w*sinh(2*a*w)/(sinh(w*(a+u))*sinh(w*(a-u)))
def V(w): return 4*pi*a*a*quad(lambda u:1/sqrt(c(u,w)*d(u,w)),[-a,0,a])
def A(w):
    # x=X(u)cos f, y=Y(u) sin f; put u=a cos(th) to remove end-point roots
    def dens(th,f):
        X=lambda s:sqrt(4*a/c(a*cos(s),w)); Y=lambda s:sqrt(4*a/d(a*cos(s),w))
        c1=lambda s:w*cot(w*(a*cos(s)+a))/2; d1=lambda s:w*coth(w*(a*cos(s)+a))/2
        X0,Y0,Xp,Yp=X(th),Y(th),diff(X,th),diff(Y,th); C,Sn=cos(f),sin(f)
        P=lambda s:c1(s)*X(s)**2; Q=lambda s:d1(s)*Y(s)**2
        v_t=diff(P,th)*C*C+diff(Q,th)*Sn*Sn; v_f=2*(Q(th)-P(th))*C*Sn; ut=-a*sin(th)
        x,y=X0*C,Y0*Sn
        E=-2*ut*v_t-w*w*(x*x-y*y)*ut**2+(Xp*C)**2+(Yp*Sn)**2
        F=-ut*v_f-Xp*C*X0*Sn+Yp*Sn*Y0*C; G=(X0*Sn)**2+(Y0*C)**2
        return sqrt(E*G-F*F)
    n=16; import numpy as np
    from mpmath.calculus.quadrature import GaussLegendre
    gl=GaussLegendre(mp).calc_nodes(3,140)   # 24-point rule on [-1,1]
    # by symmetry f in [0,pi/2] with trapezium (periodic), th in [0,pi]
    m=16; tot=mpf(0)
    for xx,ww in gl:
        th=pi*(xx+1)/2
        tot+=ww*pi/2*sum(dens(th,2*pi*(k+mpf(1)/2)/(4*m)) for k in range(m))*2*pi/m
    return tot
ws=[mpf(x)/20 for x in (4,6,8,10)]
def lead(f,f0):
    M=matrix(4,4);b=matrix(4,1)
    for i,w in enumerate(ws):
        for j in range(4): M[i,j]=w**(4*j)
        b[i]=(f(w)-f0)/w**4
    return lu_solve(M,b)[0]/pi
print('flat check',mp.nstr(A(mpf('1e-6'))-4*pi,5),mp.nstr(V(mpf('1e-6'))-2*pi/3,5))
print('dV4/(pi w^4 R^8)',mp.nstr(lead(V,2*pi/3),12),'predicted (17+3)/1890 =',mp.nstr(mpf(20)/1890,12))
print('dA/(pi w^4 R^6)',mp.nstr(lead(A,4*pi),12),'predicted 4/135 =',mp.nstr(mpf(4)/135,12))
