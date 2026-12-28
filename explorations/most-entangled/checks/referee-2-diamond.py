"""Hold the FOUR-volume of the causal diamond fixed instead of the slice's volume.  Odd waves, 4G=1, checks of each link:
1. averaged second-order curvature of the Kaluza-Klein form of an odd wave (l=2,3, exact solutions) = effective stress tensor and trace;
2. for any spherical first-order metric change with the two cones kept null: 6 dV4 = 4R dV + int_D psi R1,  psi=((R-|t|)^2-r^2)/2;
3. int_D psi L2 = N R int_0^R P^2 dr at t=0, l symbolic.   Hence Q(V4 fixed)=K+X-(1/2R^2) int psi L2 = K.   About a minute."""
import sympy as sp
t,r,th,ph,e,l,R=sp.symbols('t r theta phi e l R',positive=True)
def wave(l,c,d):      # P with P_tt=P_rr-l(l+1)P/r^2 from P(0)=sum c_j r^(l+1+2j), P_t(0)=sum d_j ...
    out=0
    for q,co in ((0,c),(1,d)):
        for j,a in enumerate(co):
            f=a*r**(l+1+2*j); m=q; k=j
            while f!=0:
                out+=f*t**m/sp.factorial(m); f=f*(((l+1+2*k)*(l+2*k)-l*(l+1)))/r**2; f=sp.powsimp(sp.expand(f)) if k>0 else 0; k-=1; m+=2
    return out
def L2(P,lam): mu=lam-2; return 2*lam/mu*(mu*P**2/r**2+(sp.diff(P,r)+P/r)**2-sp.diff(P,t)**2)
print('1. curvature'); co=(t,r,th,ph)
for ll in (2,3):
    lam=ll*(ll+1); mu=lam-2; P=wave(ll,(1,sp.Rational(1,3)),(sp.Rational(2,5),-1)); assert sp.expand(sp.diff(P,t,2)-sp.diff(P,r,2)+lam*P/r**2)==0
    Y=sp.legendre(ll,sp.cos(th))*sp.sqrt(sp.Rational(2*ll+1,1)/(4*sp.pi)); X=sp.sin(th)*sp.diff(Y,th)
    A=[-2/sp.Integer(mu)*sp.diff(r*P,r)/r**2,-2/sp.Integer(mu)*sp.diff(P,t)/r]   # KK potential A_a, connection A_a X^phi
    Xu=X/sp.sin(th)**2; g0=sp.diag(-1,1,r**2,r**2*sp.sin(th)**2); g=[g0,sp.zeros(4),sp.zeros(4)]
    for a in (0,1):
        g[1][a,3]=g[1][3,a]=r**2*A[a]*X
        for b in (0,1): g[2][a,b]=r**2*A[a]*A[b]*X*Xu
    i0=g0.inv(); i1=-i0*g[1]*i0; i2=-i0*g[2]*i0+i0*g[1]*i0*g[1]*i0; inv=[i0,i1,i2]
    pt={t:sp.Rational(1,3),r:sp.Rational(3,4)}; I4=range(4)
    low=[[[[ (sp.diff(g[o][m,j],co[k])+sp.diff(g[o][m,k],co[j])-sp.diff(g[o][j,k],co[m]))/2 for k in I4] for j in I4] for m in I4] for o in range(3)]
    G=[[[[sp.expand(sum(inv[p][i,m]*low[o-p][m][j][k] for p in range(o+1) for m in I4)) for k in I4] for j in I4] for i in I4] for o in range(3)]
    def Ric(o,j,k):
        x=sum(sp.diff(G[o][i][j][k],co[i])-sp.diff(G[o][i][j][i],co[k]) for i in I4)
        return x+sum(G[p][i][i][m]*G[o-p][m][j][k]-G[p][i][k][m]*G[o-p][m][j][i] for p in range(o+1) for i in I4 for m in I4)
    rc=[[[Ric(o,j,k).subs(pt) for k in I4] for j in I4] for o in range(3)]
    print('  l',ll,' first order vanishes:',all(sp.simplify(rc[1][j][k])==0 for j in I4 for k in I4),end=' ')
    R2=sum(inv[p][j,k].subs(pt)*rc[2-p][j][k] for p in range(3) for j in I4 for k in I4)
    Gtt=rc[2][0][0]+R2/2        # G_tt = R_tt - g_tt R/2 on a background and first order that are flat/on shell
    av=lambda f:sp.Integral(sp.simplify(f*sp.sin(th)),(th,0,sp.pi)).evalf(20)*2*sp.pi.evalf(20)*pt[r]**2
    N=sp.Rational(2*lam,mu); H=N*(mu*P**2/r**2+(sp.diff(P,r)+P/r)**2+sp.diff(P,t)**2)
    print(' R2: ',sp.N(av(R2),12),sp.N(L2(P,lam).subs(pt),12),'  G_tt:',sp.N(av(Gtt),12),sp.N((-H/2).subs(pt),12),flush=True)
print('2. spherical metric change, cones kept null: k = 2 s (-dt^2+dr^2) + 2 k r^2 dOmega')
T=sp.symbols('T',real=True)
def dia(f):   # f(psi,t); lower half by t->-T
    F=lambda s:sp.expand(sp.integrate(sp.expand(f(((1-T)**2-r**2)/2).subs(t,s*T)),(r,0,1-T)))
    return sp.integrate(F(1)+F(-1),(T,0,1))
for s,k in ((1+t*r**2+r**2,1+3*t+t**2*r**2),(r**4+t,r**2*t**2+2*t**3),(t**2*r**2,1+r**2-t)):
    k=k+(s-k).subs(r,0)                       # smooth at the centre
    kab=[-2*s,2*s]; trk=4*s+4*k; tr3=2*s+4*k
    # R1 = d_a d_b k^ab - box k in spherical symmetry
    box=lambda f:-sp.diff(f,t,2)+sp.diff(r**2*sp.diff(f,r),r)/r**2
    div_r=sp.diff(r**2*2*s,r)/r**2-4*k/r; J_t=2*sp.diff(s,t)*-1     # d_b k^{rb}, d_b k^{tb} (k^tt=-2s)
    R1=sp.simplify(sp.diff(J_t,t)+sp.diff(r**2*div_r,r)/r**2-box(trk))
    dV4=dia(lambda psi:r**2*trk/2); dV=sp.integrate((r**2*tr3/2).subs(t,0),(r,0,1)); print('  ',sp.simplify(6*dV4-4*dV-dia(lambda psi:psi*r**2*R1)))
print('3. the diamond integral, l symbolic')
lam=l*(l+1); N=2*lam/(lam-2)
P=wave(l,(1,sp.Rational(1,3)),(sp.Rational(2,5),-1)); q=sp.expand(sp.simplify(P/r**(l+1))); rp=lambda f:sp.diff(f,r)+(l+1)*f/r
Lg=sp.expand((lam-2)*q**2/r**2+(rp(q)+q/r)**2-sp.diff(q,t)**2); Lg=sp.expand(sp.expand(Lg)*r**2)   # times r^(2l)
half=0; S=0
for (i,j),c in sp.Poly(Lg,t,r).terms():
    if i%2: continue                                              # odd in t cancels between the halves
    # 2 int_0^1 dT T^i int_0^(1-T) dr r^(2l+j) ((1-T)^2-r^2)/2
    a=2*l+j; rad=(1/(a+1)-1/(a+3))/2                               # times (1-T)^(a+3)
    half+=2*sp.factor(c)*rad*sp.factorial(i)/sp.prod([a+4+m for m in range(i+1)])
for (j,),c in sp.Poly(sp.expand(q.subs(t,0)**2),r).terms(): S+=c/(2*l+2+j+1)
print('   int psi L2/N - R int P^2 =',sp.cancel(sp.together(sum(sp.cancel(x) for x in sp.Add.make_args(half-S)))))
