import sympy as sp, random
from mpmath import mp, mpf, findroot
mp.dps=40
def test(name,X,g,N,phi,A,al,V,D=4,Bterm=0,pts=None,rng=None,mag=None):
    """g: list of diagonal spatial metric comps. checks field eqs, then the full off-critical identities, at random points"""
    n=len(X); det=sp.sqrt(sp.prod(g)); 
    Lap=lambda f:sum(sp.diff(det/g[i]*sp.diff(f,X[i]),X[i]) for i in range(n))/det
    ip=lambda a,b:sum(sp.diff(a,X[i])*sp.diff(b,X[i])/g[i] for i in range(n))
    p=sp.Symbol('p'); k=sp.Rational(2*(D-3),D-2); K=k+al**2
    Vv=V(phi); Vp=sp.diff(V(p),p).subs(p,phi); L=sp.log(N); S=L+al*phi; W=A*sp.exp(-S)
    E2=sp.exp(-2*al*phi)*ip(A,A)/N**2; c=-Vv/(D-2)+al*Vp/4
    ex=[Lap(N)/N-(-Vv/(D-2)+k*E2), Lap(A)-ip(A,L)-2*al*ip(A,phi), Lap(phi)+ip(L,phi)-Vp/4-al*E2]
    b=Lap(W)+ip(L,W)+2*K*W**2*ip(S,W)+W*(c+K*ip(W,W)-(1-K*W**2)*ip(S,S))
    q,m=sp.Rational(13,10),sp.Rational(7,10)
    U=m*sp.exp(S)-q*A
    # general U identity: E2=e^{-2S}|m e^S dS - dU|^2/q^2
    u=Lap(U)-(ip(L,U)+2*al*ip(phi,U)) - m*sp.exp(S)*(c-ip(S,S)+K*E2)
    fs=[sp.lambdify(X,e,'mpmath') for e in ex+[b,u]]
    out=[0]*5
    for _ in range(6):
        P=[mpf(random.uniform(*r)) for r in rng]; vals=[abs(f(*P)) for f in fs]; out=[max(a,x) for a,x in zip(out,vals)]
    print(name,'EOM res',[mp.nstr(o,2) for o in out[:3]],'| W identity',mp.nstr(out[3],2),'| U identity',mp.nstr(out[4],2),flush=True)
    return dict(X=X,W=W,A=A,S=S,Lap=Lap,ip=ip,c=c,K=K,g=g,N=N,phi=phi)
r,th,ph,x,y=sp.symbols('r theta phi x y',positive=True)
R=sp.Rational; z0=sp.Integer(0)
f=1-2*R(9,10)/r+R(1,2)/r**2+r**2
test('RN-AdS',[r,th,ph],[1/f,r**2,r**2*sp.sin(th)**2],sp.sqrt(f),z0,R(3,2)-sp.sqrt(R(1,2))/r,z0,lambda p:-6+0*p,rng=[(2,5),(.3,2.8),(0,1)])
for D in(5,6):
    d=D-3; ang=sp.symbols('t1:%d'%(D-1)); gg=[];fac=r**2
    for t in ang: gg.append(fac);fac*=sp.sin(t)**2
    qq=R(1,2); f=1-R(9,10)/r**d+qq**2/r**(2*d)+r**2; Aq=qq*sp.sqrt(R(D-2,2*(D-3)))
    test('RN-AdS D=%d'%D,[r]+list(ang),[1/f]+gg,sp.sqrt(f),z0,R(3,2)-Aq/r**d,z0,lambda p:-(D-1)*(D-2)+0*p,D=D,rng=[(2,5)]+[(.5,2.5)]*(D-2))
# charged AdS C-metric
def cm(a,mm,e,lam):
    Q=(r**2-2*mm*r+e**2)*(1-a**2*r**2)-lam*r**4/3; P=1-2*a*mm*sp.cos(th)+a**2*e**2*sp.cos(th)**2; O=1/(1-a*r*sp.cos(th))**2
    return [O*r**2/Q,O*r**2/P,O*P*r**2*sp.sin(th)**2],sp.sqrt(O*Q)/r,-e/r
CM={}
for lam in(-3,0,R(1,100)):
    g,N,A=cm(R(1,5),R(1),R(4,5),R(lam)); CM[lam]=test('charged C-metric Lambda=%s'%lam,[r,th,ph],g,N,z0,R(3,2)+A,z0,lambda p,l=lam:2*R(l)+0*p,rng=[(2.2,3.6),(.4,2.7),(0,1)])
# Gao-Zhang
GZ={}
for al in(R(1,2),R(1),R(17,10)):
    rp,rm=R(1),R(3,5); lam=-3; a2=al**2; H=1-rm/r
    f=(1-rp/r)*H**((1-a2)/(1+a2))-R(lam,3)*r**2*H**(2*a2/(1+a2)); ph0=al/(1+a2)*sp.log(H); Q=sp.sqrt(rp*rm/(1+a2))
    V=lambda p,al=al,a2=a2:R(2*lam,3)/(1+a2)**2*(a2*(3*a2-1)*sp.exp(-2*p/al)+(3-a2)*sp.exp(2*p*al)+8*a2*sp.exp(p*al-p/al))
    GZ[al]=test('Gao-Zhang alpha=%s'%al,[r,th,ph],[1/f,r**2*H**(2*a2/(1+a2)),r**2*H**(2*a2/(1+a2))*sp.sin(th)**2],sp.sqrt(f),ph0,R(3,2)-Q/r,al,V,rng=[(1.5,4),(.3,2.8),(0,1)])
# dilaton-Weyl (non-spherical, V=0): charge up a vacuum Weyl metric N0=e^psi, axisymmetric harmonic psi of two rods/points (Curzon pair not needed; use Zipoy-Voorhees)
rho,zz=sp.symbols('rho z',positive=True)
for al in(R(1,2),R(17,10)):
    a2=al**2; dl=R(3,5)
    # vacuum Zipoy-Voorhees in prolate coords x>1,y: N0^2=((x-1)/(x+1))^delta
    X_,Y_=x,y; f0=((x-1)/(x+1))**dl
    e2k=((x**2-1)/(x**2-y**2))**(dl**2)
    gx=e2k*(x**2-y**2)/(x**2-1)/f0; gy=e2k*(x**2-y**2)/(1-y**2)/f0; gp=(x**2-1)*(1-y**2)/f0
    # seed with scalar: try charged solution N^2=N0^2 F^{-2/(1+a2)}, h=h0 F^{2/(1+a2)}, F=(1-b^2 f0)/(1-b^2); e^{2 al phi}=F^{-2a2/(1+a2)}
    b=R(2,5); F=(1-b**2*f0)/(1-b**2); s=2/(1+a2)
    N=sp.sqrt(f0)*F**(-s/2); phi=-al/(1+a2)*sp.log(F)
    A=sp.sqrt(1/(1+a2))*b*f0/F+R(1,3)   # potential of the Harrison form
    # e^{2 al phi}=F^{-2a2/(1+a2)}
    test('charged dilaton Zipoy-Voorhees alpha=%s'%al,[x,y,ph],[gx*F**s,gy*F**s,gp*F**s],N,phi,A,al,lambda p:0*p,rng=[(1.5,4),(-.8,.8),(0,1)])
# critical points in C-metric: pick theta, find r with dA || dN, choose the gauge so that grad P=0
print('--- critical points of P off the symmetry axis, AdS C-metric')
for lam in(-3,):
    d=CM[lam]; X=d['X']; A0=d['A']; N=d['N']
    # grad A only has r-component => critical needs dN/dtheta=0 or A+c.. ; dA/dth=0 so need N_th=0
    Nt=sp.lambdify([r,th],sp.diff(N,th),'mpmath')
    print('A depends on r only; N_theta at random pts',[mp.nstr(Nt(mpf(3),mpf(t)),5) for t in(.5,1.2,2.)])
# genuinely off-axis critical points: use combination b-field? The C-metric A=A(r), so choose the *axis* poles; on the axis theta=0 or pi test full 3D Laplacian (regular limit)
for lam in(-3,):
    a,mm,e=R(1,5),R(1),R(4,5)
    g,N,A=cm(a,mm,e,R(lam)); X=[r,th,ph]
    L=sp.log(N); det=sp.sqrt(sp.prod(g)); ip=lambda u,v:sum(sp.diff(u,X[i])*sp.diff(v,X[i])/g[i] for i in range(3))
    Lap=lambda u:sum(sp.diff(det/g[i]*sp.diff(u,X[i]),X[i]) for i in range(3))/det
    k0=sp.Symbol('k0'); P=(A+k0)/N; g2=ip(L,L)
    F1=sp.lambdify([r,th,k0],[Lap(P)/P,ip(L,L),P,sp.diff(P,r),sp.diff(P,th)],'mpmath'); dA=sp.lambdify(r,sp.diff(A,r)/1,'mpmath'); dL=sp.lambdify([r,th],sp.diff(L,r),'mpmath'); Af=sp.lambdify(r,A,'mpmath')
    for r0 in(2.5,3.2):
        t=mpf('1e-9'); r0=mpf(r0); K0=dA(r0)/dL(r0,t)-Af(r0); v=F1(r0,t,K0)
        print('axis pt r=%s: P=%s dP=(%s,%s)  Lap P/P=%s  rule -[3-(1-P^2)g^2]=%s'%(r0,mp.nstr(v[2],8),mp.nstr(v[3],2),mp.nstr(v[4],2),mp.nstr(v[0],12),mp.nstr(-(3-(1-v[2]**2)*v[1]),12)))
    # now tune m/e-like: find r0 with P=1
    h=lambda rr:F1(rr,mpf('1e-9'),dA(rr)/dL(rr,mpf('1e-9'))-Af(rr))[2]-1
    import mpmath
    for s0 in (1.7,2.,2.5,3.,4.):
        try:
            rr=mpmath.findroot(h,s0); K0=dA(rr)/dL(rr,mpf('1e-9'))-Af(rr); print('P=1 at r=',mp.nstr(rr,10),'Lap P/P=',mp.nstr(F1(rr,mpf('1e-9'),K0)[0],15)); break
        except Exception as ex: pass
