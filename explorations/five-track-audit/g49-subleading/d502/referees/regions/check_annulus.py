"""Exact (g->0 at fixed chi) cylinder with dotted triplet angle i s.  h = chi^2 = ND L0 gap.
C(h,s) = -4 int dt/t e^{-ht} [theta1(z)theta4/(theta1' theta4(z))]^2, z=st/2, nome e^{-t/2}.
Saturated lambda^8 top: T = (pi/tanh(pi s))^4 Lap_chi^2 exp C /1920 (dressing from repo D347/GEOMETRY, an input)."""
import sys, mpmath as mp, sympy as sp
mp.mp.dps=20; bad=[]
def ok(n,c,i=""):
    print(("PASS " if c else "FAIL ")+n,i)
    if not c: bad.append(n)
th=lambda j,z,q:mp.jtheta(j,z,q)
# A. derive the theta ratio from the spin-structure sum with angles a,b=pi tau/2 +- z
def ss(z,t):
    q=mp.exp(-t/2); pt=mp.mpc(0,t/2); a=pt/1+0; a=mp.mpc(0,t/4)+z; b=mp.mpc(0,t/4)-z   # pi*tau = i t/2
    S=sum(sg*th(j,a,q)*th(j,b,q)*th(j,0,q)**2 for j,sg in ((3,1),(4,-1),(2,-1)))
    return S/(th(1,a,q)*th(1,b,q)*mp.jtheta(1,0,q,1)**2)
def f(z,t):
    if t<4:   # modular image, tau=i t/2pi, nome exp(-2pi^2/t)
        ta=mp.mpc(0,t/(2*mp.pi)); q=mp.exp(-2*mp.pi**2/t)
        return ta*th(1,z/ta,q)*th(2,0,q)/(mp.jtheta(1,0,q,1)*th(2,z/ta,q))
    return f0(z,t)
def f0(z,t):
    q=mp.exp(-t/2); return th(1,z,q)*th(4,0,q)/(mp.jtheta(1,0,q,1)*th(4,z,q))
for t in (1.5,3.,6.):
    v=[ss(z,mp.mpf(t))/f(z,mp.mpf(t))**2 for z in (.2,.5,1.1)]
    ok(f"spin-structure sum / theta ratio independent of angle, t={t}",max(abs(x/v[0]-1) for x in v)<1e-12,mp.nstr(v[0],8))
ok("modular image",abs(f(mp.mpf('.4'),mp.mpf(3))/f0(mp.mpf('.4'),mp.mpf(3))-1)<1e-15)
# B. both channels
s=mp.mpf('.3')
ok("closed channel t->0: f -> (t/2pi) tanh(pi s)",abs(f(s*.05/2,mp.mpf('.05'))/(mp.mpf('.05')/(2*mp.pi)*mp.tanh(mp.pi*s))-1)<1e-12)
def C(h,s): return -4*mp.quad(lambda t:mp.exp(-h*t)/t*f(s*t/2,t)**2,[0,1,3,6,12,25,60,60+40/h])
ok("light limit",abs(C(mp.mpf('.02'),mp.mpf('.02'))-mp.log(.5))<5e-3)
ok("closed limit h=60: C = -(tanh(pi s)/(pi h))^2",abs(C(mp.mpf(60),s)/(-(mp.tanh(mp.pi*s)/(mp.pi*60))**2)-1)<1e-6)
# C. series in s:  f^2 = sn^2(u)/theta3^4, u=z theta3^2, m=theta2^4/theta3^4
U,M=sp.symbols('U M'); sn=U-(1+M)*U**3/6+(1+14*M+M**2)*U**5/120-(1+135*M+135*M**2+M**3)*U**7/5040
sq=sp.Poly(sp.expand(sn**2),U); A=[sp.lambdify(M,sq.coeff_monomial(U**(2*k))) for k in range(1,5)]
def w(k,t):
    if t<4:
        q=mp.exp(-2*mp.pi**2/t); t3=th(3,0,q)**2; m=(th(4,0,q)**2/t3)**2; t3*=2*mp.pi/t
        return A[k-1](m)*t3**(2*k-2)
    q=mp.exp(-t/2); t3=th(3,0,q)**2; m=(th(2,0,q)**2/t3)**2
    return A[k-1](m)*t3**(2*k-2)            # coefficient of z^{2k} in f^2
ok("sn series matches f",abs(sum(w(k,mp.mpf(2))*mp.mpf('.01')**(2*k) for k in range(1,5))/f(mp.mpf('.01'),mp.mpf(2))**2-1)<1e-12)
def cder(k,j,h): # d^j/dh^j c_k
    return -4*(-1)**j/mp.mpf(4)**k*mp.quad(lambda t:mp.exp(-h*t)*t**(2*k-1+j)*w(k,t),[0,.5,2,5,12]+[12+x/h for x in (1,4,10,20,40,70)] if h<3 else [0,1/h,4/h,10/h,25/h,60/h]) 
# symbolic top expansion
H,S,Y=sp.symbols('H S Y'); cs=[sp.Function(f'c{k}')(H) for k in range(1,5)]
L=sum(c*S**(k+1) for k,c in enumerate(cs))           # S=s^2
ex=sp.series(sp.exp(sum(sp.Symbol(f'q{k}')*S**k for k in range(1,5))),S,0,5).removeO()
ex=sp.expand(ex); lap=lambda u:12*sp.diff(u,H)+4*H*sp.diff(u,H,2)
E=[lap(lap(ex.coeff(S,k).subs({sp.Symbol(f'q{j}'):cs[j-1] for j in range(1,5)}))) for k in range(5)]
ok("single massless closed exchange 1/h^2 is harmonic",lap(H**-2)==0)
# y=tanh(pi s)/pi ; s^2 as series in y^2
yy=sp.symbols('yy'); aser=sp.series(sp.atanh(sp.Symbol('v'))**2,sp.Symbol('v'),0,10).removeO()
s2=sp.expand(aser.subs(sp.Symbol('v'),sp.pi*yy)/sp.pi**2)
def coeffs(h):
    val={}
    for k in range(1,5):
        for j in range(5): val[(k,j)]=cder(k,j,h)
    out=[]
    for e in E:
        for k in range(1,5):
            for j in range(4,0,-1): e=e.subs(sp.Derivative(cs[k-1],(H,j)) if j>1 else sp.Derivative(cs[k-1],H),sp.Float(str(val[(k,j)]),20)) if e!=0 else e
            e=e.subs(cs[k-1],sp.Float(str(val[(k,0)]),20)) if e!=0 else e
        out.append(mp.mpf(str(sp.N(e.subs(H,sp.Float(str(h),20)),20))) if e!=0 else mp.mpf(0))
    # T*1920 = sum_k E_k (s^2)^k / y^4, as series in y^2
    ser=sp.expand(sum(sp.Float(str(out[k]),20)*s2**k for k in range(1,5)))
    return [mp.mpf(str(sp.N(ser.coeff(yy,2*m),20)))/1920 for m in range(1,5)]
lt=[mp.mpf(1),mp.mpf(-7),mp.mpf('25.2')]
print("   h :  y^-2 coefficient (must vanish) ; h^{6+n} T_n / light coefficient, n=0,2,4")
tab={}
for h in (.02,.1,.3,1,2,3,5,7,10,40):
    h=mp.mpf(h); c=coeffs(h); r=[c[1]*h**6/lt[0],c[2]*h**8/lt[1],c[3]*h**10/lt[2]]; tab[float(h)]=r
    ok('no y^-2 term',abs(c[0])*h**6<1e-12); print("  ",mp.nstr(h,4),mp.nstr(c[0]*h**6,4),[mp.nstr(x,8) for x in r])
ok("small h -> 1 (light strings)",all(abs(x-1)<.02 for x in tab[.02]))
ok("large h -> 1/2,1/6,1/24 (exponentiated massless exchange)",all(abs(x*n-1)<1e-3 for x,n in zip(tab[40.],(2,6,24))),[mp.nstr(x*n,10) for x,n in zip(tab[40.],(2,6,24))])
ok("ratio bounded by 3 on sample",all(abs(x)<3 for r in tab.values() for x in r))
# D. flux form: int_H^oo h^2 T dh = -4 H^3 (Lap e^C)'(H) (pi/tanh)^4/1920 -> 0 as H->0 at fixed s>0, so the full angle integral
#    has support only at s=0: pure-cylinder outer region leaves no separate g^{7/2} term in F^4.
ss_=mp.mpf('.3')
def mder(j,h): return mp.quad(lambda t:(-t)**j/t*mp.exp(-h*t)*4*(mp.sin(ss_*t/2)**2-f(ss_*t/2,t)**2),[0,1,3,6,12,25,50,90])
def flux(H0):
    m=[mder(j,H0) for j in range(4)]; xs=sp.Symbol('xs')
    g=sp.exp(sum(sp.Symbol(f'm{j}')*xs**j/sp.factorial(j) for j in range(4)))*(H+xs)**2/((H+xs)**2+S)
    num=lambda e:mp.mpf(str(sp.N(e.subs({xs:0,H:sp.Float(str(H0),20),S:sp.Float(str(ss_**2),20),**{sp.Symbol(f'm{j}'):sp.Float(str(m[j].real),20) for j in range(4)}}),20)))
    D2,D3=num(sp.diff(g,xs,2)),num(sp.diff(g,xs,3))
    return -4*H0**3*(4*H0*D3+16*D2)*(mp.pi/mp.tanh(mp.pi*ss_))**4/1920
fl=[flux(mp.mpf(x)) for x in ('.4','.001','.0001')]
ok("flux at h->0 vanishes like h^3 (fixed s=.3)",abs(fl[2]/fl[1]*1000-1)<.02 ,[mp.nstr(x,6) for x in fl])
print("FAILED:",bad); sys.exit(bool(bad))
