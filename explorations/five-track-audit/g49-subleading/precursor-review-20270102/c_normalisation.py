"""Independent checks of sections 2, 5 and 7, plus one absolute-normalisation test
the manuscript does not make.  Exit status nonzero on failure."""
import mpmath as mp, sympy as sp, numpy as np
mp.mp.dps=30
def near(a,b,t,msg):
    if abs(a-b)>t*max(1,abs(b)): raise AssertionError((msg,a,b))
# --- section 2: cut and proper-time coefficient
b,m2,s,B=sp.symbols('beta m2 s B',positive=True)
Q4=(s*b**2/4)**2
assert sp.simplify(sp.Rational(2,15)*Q4*b/(8*sp.pi)/2-s**2*b**5/(1920*sp.pi))==0
# the (P^2)^2 moment is LOG divergent: d/dS of int ds beta^5/s ~ 1/S; three subtractions are needed
assert sp.limit(s*((1-4*m2/s)**sp.Rational(5,2)/s),s,sp.oo)==1
print('PASS sec 2 cut; the s^2 moment of a two-subtraction relation is log divergent')
# --- section 5: cutoff integrals
I1=2*(sp.atanh(B)-B);I5=2*(sp.atanh(B)-B-B**3/3-B**5/5)
assert sp.simplify(sp.diff(I1,B)-2*B**2/(1-B**2))==0 and sp.simplify(sp.diff(I5,B)-2*B**6/(1-B**2))==0
assert sp.expand((I1-I5).subs(B,1))==sp.Rational(16,15)
# exact 2D transform of G_R(m)=2(atanh B-B), B^2=1-m^2/R^2 : (4 pi/xi^2)(1-sin(R xi)/(R xi))
for R,xi in ((3,1.3),(7,.9)):
    def G(r,R=mp.mpf(R)):
        c=mp.sqrt(1-r*r/R**2); return 2*(mp.log((1+c)*R/r)-c)
    num=2*mp.pi*mp.quad(lambda r:r*G(r)*mp.besselj(0,xi*r),[0]+[R*mp.mpf(j)/8 for j in range(1,9)])
    near(num,4*mp.pi/xi**2*(1-mp.sin(R*xi)/(R*xi)),1e-8,'sharp cutoff transform')
print('PASS sharp cutoff alone converges to the proper-time answer: 4pi/xi^2 (1-sin(R xi)/(R xi))')
# brute-force lattice sums with the sharp cutoff, charge-k projection
def direct(y,V,k,R,Nx=32):
    f=4*np.pi**2/(V*y);out=np.zeros(3)
    for j in range(Nx):
        x=j/Nx;bmax=int(R/np.sqrt(f)/y)+1;tot=np.zeros(3)
        for bb in range(-bmax,bmax+1):
            r2=R*R/f-(bb*y)**2
            if r2<=0: continue
            w=np.sqrt(r2);a=np.arange(np.ceil(bb*x-w),np.floor(bb*x+w)+1)
            M=f*((a-bb*x)**2+(bb*y)**2); M=M[(M>0)&(M<R*R)]; Bb=np.sqrt(1-M/R**2)
            g1=2*(np.arctanh(Bb)-Bb); g5=g1-2*(Bb**3/3+Bb**5/5); tot+=[g1.sum(),g5.sum(),0]
        out+=tot*np.cos(2*np.pi*k*x)/Nx
    return out
sig=lambda j,k:sum(mp.mpf(d)**(-j) for d in range(1,k+1) if k%d==0)
for y,V,k in ((.35,1.,1),(.3,1.4,2)):
    o=direct(y,V,k,900.); ex=float(2*sig(1,k)*mp.exp(-2*mp.pi*k*y))
    near(o[0],ex,3e-3,'beta lattice sum');near(o[1],ex,3e-3,'beta^5 lattice sum'); print('  direct lattice',y,V,k,o[:2],'expected',ex)
# charge kernels from the proper-time integral before doing it analytically
for y,V,k in ((.2,1,1),(.8,mp.mpf('1.5'),2),(3,mp.mpf('.75'),6)):
    y,V=mp.mpf(y),mp.mpf(V); val=[]
    for pw in (-1,0):
        tot=mp.mpf(0)
        for d in range(1,k+1):
            if k%d: continue
            bb=k//d; t0=V*d/(4*mp.pi*bb)
            f=lambda z:(t0*mp.exp(z))**(pw+1)*mp.sqrt(V*y/(4*mp.pi*t0*mp.exp(z)))*mp.exp(2*mp.pi*k*y-V*y*d*d/(4*t0*mp.exp(z))-4*mp.pi**2*t0*mp.exp(z)*bb*bb*y/V)
            tot+=2*mp.quad(f,mp.linspace(-9,9,73))
        val.append(tot)
    e=sig(1,k)                                              # e^{-2 pi k y} already divided out
    near(val[0]/e,2,1e-18,'t^-1');near(val[1]/e,V/(2*mp.pi),1e-18,'t^0');near(val[1]/val[0]/6,V/(24*mp.pi),1e-18,'V/24pi')
print('PASS proper-time kernels 2 sigma_-1, (V/2pi) sigma_-1, ratio V/(24 pi)')
assert 30*sp.integrate(B**2,(B,0,1))/sp.integrate(B**6,(B,0,1))==70
# --- section 7: LSWY and SWY
def fk(s_,k,y):                                           # coefficient of e^{2 pi i k x} in Z_s
    y=mp.mpf(y)
    return 4*mp.pi**s_*mp.sqrt(y)/mp.gamma(s_)*mp.mpf(k)**(s_-.5)*sum(mp.mpf(d)**(1-2*s_) for d in range(1,k+1) if k%d==0)*mp.besselk(s_-.5,2*mp.pi*k*y)
# confirm that Fourier coefficient against a direct lattice sum for s=3/2
y0=.6;N=200;Nx=32
acc=0
for j in range(Nx):
    x=j/Nx;nn=np.arange(-N*4,N*4+1)[:,None];bb=np.arange(1,40)[None,:]
    acc+=2*(y0**1.5/((nn+bb*x)**2+(bb*y0)**2)**1.5).sum()*np.cos(2*np.pi*x)/Nx
near(acc,float(fk(mp.mpf(1.5),1,y0)),2e-3,'Z_3/2 Fourier')
for k in (1,2):
    for y in (1,5):
        r=fk(mp.mpf(1.5),k,y)/(fk(mp.mpf(1),k,y)/2)
        near(r,8*mp.sqrt(y)*k*sig(2,k)*mp.besselk(1,2*mp.pi*k*y)*mp.exp(2*mp.pi*k*y)/sig(1,k),1e-20,'f2/f1')
    near(fk(mp.mpf(1.5),k,4000)/(fk(mp.mpf(1),k,4000)/2),[4,10*mp.sqrt(2)/3][k-1],1e-4,'limit')
S,T=mp.mpf('1e-3'),mp.mpf('.7e-3');U=-S-T;g=mp.gamma
mp.mp.dps=60
tree=sum(g(-p)*g(-q)/g(1-p-q) for p,q in ((S,T),(S,U),(T,U)))
near((tree/(-mp.pi**2/2)-1)/(S*S+T*T+U*U),mp.pi**2/24,2e-2,'SWY 5.3 ratio'); mp.mp.dps=30
print('PASS LSWY ratio, limits 4 and 10 sqrt2/3, SWY pi^2/24')
# --- power counting: V_E/alpha' = (V/l_P^2)^(3/2)/(2 pi), so V_E->0 is exactly where the M5 EFT fails
gB,rho=sp.symbols('g rho',positive=True); gA=gB/rho
V=(2*sp.pi)**2*gA/rho; lP2=gA**sp.Rational(2,3); VE=V/sp.sqrt(gB)
assert sp.simplify(VE-(V/lP2)**sp.Rational(3,2)/(2*sp.pi))==0 and sp.simplify(VE/(12*sp.pi)-sp.pi*sp.sqrt(gB)/(3*rho**2))==0
T5=1/((2*sp.pi)**5*gA**2); T3=1/((2*sp.pi)**3*gB); assert sp.simplify(T5*V-T3)==0
print('PASS dictionary; V_E/alpha\' is a power of V/l_P^2')
# --- absolute normalisation test (not in the manuscript) ------------------------------
# Quadratic fluctuation action (1/2)(g-h-K4)dphi dphi: cross term of -log Z is -(1/2) I_full with
# N_full=(h:K4)s^2/4, i.e. -(h:K4)s^2/(128 pi^2) Sigma(-log m^2).  Classical cross term: -(T3/2) h:K4.
# ratio = s^2/(64 pi^2 T3) * Sigma(-log m^2);   Kronecker: perturbative part pi y/3, charge k 2 sigma_-1 e^-..
a_,y_=sp.symbols('alpha y',positive=True); T3=y_/((2*sp.pi)**3*a_**2)
pert=sp.simplify(1/(64*sp.pi**2*T3)*sp.pi*y_/3); assert sp.simplify(pert-sp.pi**2*a_**2/24)==0
# LSWY (3.9)-(3.11): relative correction f1 t_E^2, t_E=alpha s_E/2, s_E=s/sqrt(y); charge k of f1 is pi sigma_-1
assert sp.simplify(2/(64*sp.pi**2*T3)-sp.pi*(a_/2)**2/y_)==0
print('PASS absolute test: bubble gives 1+pi^2 alpha\'^2 s^2/24 and charge-k part pi sigma_-1 t_E^2')
