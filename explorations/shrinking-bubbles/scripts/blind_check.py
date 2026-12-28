"""Blind stage: checks the explicit counterexample in blind.md.
(1) symbolic: the 4D Ricci scalar vanishes iff the Y equation holds;
(2) R_theta_theta at the bubble; (3) the energy, two ways (Y equation; metric + HL's quadrature)."""
import sympy as sp, mpmath as mp
r,th,ph=sp.symbols('r theta phi',positive=True)
a=sp.Function('a')(r); Y=sp.Function('Y')(r)
H=4*a+r*a.diff(r); b=Y/(r*H**2)          # beta = Y/(r H^2)
g=sp.diag(1/(a*b),r**2,r**2*sp.sin(th)**2,a); x=[r,th,sp.Symbol('p2'),ph]
gi=g.inv()
G=[[[sum(gi[i,l]*(g[l,j].diff(x[k])+g[l,k].diff(x[j])-g[j,k].diff(x[l])) for l in range(4))/2 for k in range(4)] for j in range(4)] for i in range(4)]
def ric(j,k):
    return sum(G[i][j][k].diff(x[i])-G[i][j][i].diff(x[k])+sum(G[i][i][l]*G[l][j][k]-G[i][k][l]*G[l][j][i] for l in range(4)) for i in range(4))
R=sum(gi[i,i]*ric(i,i) for i in range(4))
Yp=4*H+3*a.diff(r)/H*Y
print('Ricci scalar with Y eq:',sp.simplify(R.subs(Y.diff(r),Yp).doit()))
Rth=sp.simplify(ric(1,1).subs(Y.diff(r),Yp)); print('R_thth:',sp.simplify(Rth))
mp.mp.dps=25
def data(r0,R2,k,e):
    N=1+k*e
    A=lambda q:(1-(r0/q)**2+k*e*(1-mp.e**(-(q-r0)/e)))/N
    A1=lambda q:(2*r0**2/q**3+k*mp.e**(-(q-r0)/e))/N
    A2=lambda q:(-6*r0**2/q**4-k/e*mp.e**(-(q-r0)/e))/N
    H=lambda q:4*A(q)+q*A1(q)
    # -32E = lim Y-16 r ; integrate Z=Y-16r in s=r0/r
    pts=[1,r0/(r0+e),r0/(r0+5*e),r0/(r0+30*e),.2,.02,0]
    pts=sorted(set([mp.mpf(p) for p in pts if p<=1]),reverse=True)
    n=6000; Z=4*r0**3/R2-16*r0
    def F(s,Z):
        if s<1e-14: s=mp.mpf('1e-14')
        q=r0/s; h=H(q); return -(r0/s**2)*(4*h-16+3*A1(q)/h*(Z+16*q))
    for u,v in zip(pts[:-1],pts[1:]):
        m=300; dt=(v-u)/m; s=u
        for i in range(m):
            k1=F(s,Z);k2=F(s+dt/2,Z+dt/2*k1);k3=F(s+dt/2,Z+dt/2*k2);k4=F(s+dt,Z+dt*k3)
            Z+=dt/6*(k1+2*k2+2*k3+k4); s+=dt
    E1=-Z/32
    bound=-(r0**3/R2-3*r0-3*(r0+k*e*e)/N)/8
    return E1,bound,1-4*r0/(R2*A1(r0))
for p in [(1,mp.mpf(1)/8,0,mp.mpf(1)),(1,mp.mpf(1)/8,98,mp.mpf(1)/49),(1,mp.mpf(1)/8,400,mp.mpf(1)/400),(1,mp.mpf(1)/7,1000,mp.mpf(1)/1000)]:
    E,bd,Rt=data(*p); print([mp.nstr(z,6) for z in p],'E=',mp.nstr(E,10),'bound',mp.nstr(bd,8),'R_thth(r0)=',mp.nstr(Rt,6))
print('undented exact E at R2=1/8:',mp.nstr(-(8-1)/(2*mp.sqrt(2)),10))
