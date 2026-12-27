from mpmath import mp, mpf, sqrt, findroot, diff, matrix, eigsy, eig
mp.dps=40
# A. charged C-metric with Lambda: find balance points on the axis x=1-ish root and general; compute Hessian eigenvalues
m0,e,A=mpf(1)/10,mpf(1)/17,mpf(1)/2
def run(L,k):   # k=q/m
    G=lambda x:1-x**2-2*m0*A*x**3-e**2*A**2*x**4
    F=lambda y:-(1-y**2+2*m0*A*y**3-e**2*A**2*y**4)-L/(3*A**2)
    N=lambda x,y: sqrt(-0+(-1)*(-F(y)))/(A*(x+y)) if False else sqrt(abs(F(y)))/(A*(x+y))
    ph=lambda y:e*y
    return G,F,N,ph
def hess(L,k,x0=None):
    G,F,N,ph=run(L,k)
    # static region needs g_tt=-Fy/(..)>.. sign: metric diag(-FY,1/FY,1/G,G)/(A^2 (x+y)^2), FY>0
    U=lambda x,y:N(x,y)-k*ph(y)
    # equilibrium: dU=0 needs dN/dx=0 -> only where G=0 (axis) matters: on axis x=xa, regular coordinate s with ds=dx/sqrt(G)
    xa=findroot(G,0.95)
    res=[]
    for y0 in [mpf(j)/10 for j in range(11,80,4)]:
        try: ys=findroot(lambda y: diff(lambda t:U(xa,t),y),y0)
        except Exception: continue
        if F(ys)<=0 or ys+xa<=0: continue
        if any(abs(ys-r)<1e-8 for r in res): continue
        res.append(ys)
        O=A*(xa+ys); Nn=N(xa,ys)
        # proper derivs: along axis e_y=O sqrt(F) d_y ; at crit point Hess_yy=O^2 F U_yy
        hyy=O**2*F(ys)*diff(lambda t:U(xa,t),ys,2)
        # transverse: near axis x-xa ~ G'(xa)/4 * s^2, => U_ss = U_x G'/2 ; two transverse directions
        ht=O**2*diff(U,(xa,ys),(1,0))*diff(G,xa)/2
        a2=(O**2*F(ys)*diff(lambda t:N(xa,t),ys)**2)/Nn**2
        tr=(hyy+2*ht)/Nn
        print(' L',mp.nstr(L,4),'q/m',mp.nstr(k,4),'y',mp.nstr(ys,8),'eig/(mN)',mp.nstr(hyy/Nn,8),mp.nstr(ht/Nn,8),'trace',mp.nstr(tr,12),'pred',mp.nstr(-L-(1-1/k**2)*a2,12),'rate',mp.nstr(sqrt(max(-hyy,-2*ht/2)/Nn),8),'bound',mp.nstr(sqrt((L+(1-1/k**2)*a2)/3),8))
print('A. charged C-metric on-axis balance points')
for L in [mpf(0),mpf(1)/10,mpf(-1)/5]:
    for k in [mpf(1),mpf(3)/2,mpf(5),mpf(1)/2,-mpf(3)]: hess(L,k)
# B. dyonic RN and RN Q>M, q<m
print('B. RN type')
def rn(M,Q,P,k,r0,L=mpf(0)):
    f=lambda r:1-2*M/r+(Q**2+P**2)/r**2-L*r**2/3
    U=lambda r:sqrt(f(r))-k*(-Q/r)*(-1)  # A_t sign chosen so that like charges repel: energy = N + kQ/r
    U=lambda r:sqrt(f(r))+k*Q/r
    rs=findroot(lambda r:diff(U,r),r0); Nn=sqrt(f(rs))
    print('  M,Q,P,k',mp.nstr(M,4),mp.nstr(Q,4),mp.nstr(P,4),mp.nstr(k,4),'r*',mp.nstr(rs,8),'radial',mp.nstr(f(rs)*diff(U,rs,2)/Nn,8),'tangential 0; pred trace',mp.nstr(-L-(1-1/k**2)*diff(lambda r:sqrt(f(r)),rs)**2*f(rs)/f(rs)+P**2/rs**4,8))
rn(mpf(1),mpf('1.2'),mpf(0),mpf('0.5'),2.3)
rn(mpf(1),mpf('0.3'),mpf('1.1'),mpf(1),1.53)
rn(mpf(1),mpf('0.8'),mpf(0),mpf(3),2.0)
# C. physical numbers
c=mpf('2.99792458e8'); Lam=mpf('1.1e-52')
print('C. Lambda rate 1/s',mp.nstr(sqrt(Lam/3)*c,4),' Earth-gravity rate g/(c sqrt3)',mp.nstr(mpf('9.81')/c/sqrt(3),4),'1/s; time yr',mp.nstr(c*sqrt(3)/mpf('9.81')/mpf('3.156e7'),4),' crossover accel m/s2',mp.nstr(sqrt(Lam)*c**2,3))
G=mpf('6.6743e-11');ke=mpf('8.98755e9');qe=mpf('1.602177e-19')
print('   mass for one e at q=m: kg',mp.nstr(qe*sqrt(ke/G),5),' e/m electron',mp.nstr(qe*sqrt(ke/G)/mpf('9.10938e-31'),4),'proton',mp.nstr(qe*sqrt(ke/G)/mpf('1.67262e-27'),4))
