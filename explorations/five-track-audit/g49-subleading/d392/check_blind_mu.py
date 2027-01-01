"""Blind check: one soft dilaton on the D(-1)/D(-1) and D(-1)/D3 annuli.
Strip w in (0,pi), w ~ w+2 pi i t, D(-1) at Re w=0. Conventions in BLIND-MU.md.
omega = (1/2) delta ln y; all final numbers are in units of omega."""
from mpmath import mp, mpf, mpc, jtheta, pi, exp, log, sin, cos, tan, cot, diff, quad, sqrt, atan, acot, matrix, eig
mp.dps = 30
def th(n, z, q): return jtheta(n, z, q)
def nome(t): return exp(-pi*t)
def E(w, t):  q=nome(t); return 2*th(1, w/2, q)/jtheta(1, 0, q, 1)
def eta(t):   q=nome(t); return (jtheta(1, 0, q, 1)/2)**(mpf(1)/3)
def S(n, w, t): q=nome(t); return jtheta(1,0,q,1)*th(n,w/2,q)/(2*th(n,0,q)*th(1,w/2,q))   # <psi psi>
def lng(w, t): q=exp(-pi*t/2); return log(th(1,w/4,q)/th(2,w/4,q))                         # DN propagator
def Qdd(w, t): return -diff(lambda v: log(E(v,t)), w, 2)
def Qdn(w, t): return -diff(lambda v: lng(v,t), w, 2)
sw = {2:3, 3:2}                       # DN fermions have the opposite moding

def close(a,b,tol=1e-10): assert abs(a-b) <= tol*(1+abs(a)+abs(b)), (a,b)

# 1. Unmarked mixed annulus: each channel is N(t)=2/theta4^4; two real states per... N(oo)=2
for t in (mpf('0.4'), 1, mpf('2.3')):
    q=nome(t); N=th(2,0,q)**2*th(3,0,q)**2/(2*eta(t)**6*th(4,0,q)**2)
    close(N, 2/th(4,0,q)**4)
close(2/th(4,0,nome(20))**4, 2)
print("1 unmarked mixed: N_NS=N_R=2/theta4^4, retained limit 2 : ok")

# 2. thesis (2.109), and its validity spin structure by spin structure
t=mpf('0.7'); q=nome(t); p=mpc('0.9','0.6')
d3=diff(lambda v: log(E(v,t)),p,3); dE=diff(lambda v: log(E(v,t)),p)
def dth(n): return diff(lambda v: log(th(n,v/2,q)),p)
for n in (2,3,4):                     # 1/(P-e_nu) P' form: holds for each nu, 2 d ln E is common
    close((th(n,0,q)/th(n,p/2,q))**2*E(p,t)**2*d3, -2*dth(n) + 2*dE)
L1=sum((-1)**n*th(n,0,q)**6/th(n,p/2,q)**2*E(p,t)*d3 for n in (2,3,4))
L2=sum((-1)**n*th(n,0,q)**6/th(n,p/2,q)**2*E(p,t)**2*d3 for n in (2,3,4))
R =2*sum((-1)**n*th(n,0,q)**4*dth(n) for n in (2,3,4))
close(L2,-R); assert abs(L1-R)>1e-3 and abs(L1+R)>1e-3
print("2 (2.109) holds as LHS=-RHS with E^2 (as printed, with E^1 and +, it fails); holds per nu up to a common term")

# 3. ghost correlator <(xi(x1)-xi(x2)) eta(y) e^{phi}(a) e^{-phi}(b)>/Z and the PCO Ward identity
def gh(n,x1,x2,y,a,b,t):
    q=nome(t); f=lambda w: th(n,w/2,q); Q=a-b
    return f(x1+x2-2*y+Q)*f(0)/(f(x2-y+Q)*f(x1-y+Q))*E(x1-x2,t)/(E(x1-y,t)*E(x2-y,t))*E(a-b,t)
t=mpf('0.8')
a1=gh(2,mpf('0.3'),mpf('1.1'),mpf('0.7'),mpf('0.7'),-mpf('0.7'),t)
a2=gh(2,mpf('1.1'),mpc(2,1),mpf('0.7'),mpf('0.7'),-mpf('0.7'),t)
a3=gh(2,mpf('0.3'),mpc(2,1),mpf('0.7'),mpf('0.7'),-mpf('0.7'),t); close(a1+a2,a3)
def Ffun(n,u,L,t,kind): # F=<B_t (xi(-u)-xi(L)) eta e^phi psi(u) c e^-phi psi(-u)>/Z
    s=S(n,2*u,t) if kind=='dd' else S(sw[n],2*u,t)
    return s*gh(n,-u,L,u,u,-u,t)
def Ia(u,t,kind): return 2*(Qdd if kind=='dd' else Qdn)(2*u,t)
def T1(n,u,L,t,kind):
    q=nome(t); s=S(n,L+u,t) if kind=='dd' else S(sw[n],L+u,t)
    return 2*(Qdd if kind=='dd' else Qdn)(u-L,t)*s*E(L+u,t)*th(n,0,q)/th(n,(L+u)/2,q)
import itertools
L=mpc('1.9','0.9'); u=mpf('0.8'); t=mpf('0.8'); sols=None
for kind in ('dd','dn'):
    for n in (2,3):
        F_u=diff(lambda v:Ffun(n,v,L,t,kind),u); F_L=diff(lambda v:Ffun(n,u,v,t,kind),L)
        good={(a,b,c) for a,b,c in itertools.product((1,-1),repeat=3)
              if abs(Ia(u,t,kind)-a*T1(n,u,L,t,kind)-b*F_L-c*F_u)<1e-9}
        sols=good if sols is None else sols&good
print("3 Ward identity I_closed - I_moved = d_u F, sign solutions common to DD,DN,NS,R:",sols); assert sols

# 4. zero-mode limit: PCO on the loop leaves no zero-mode integrand; F -> (1/2)cot u (DD), 1/(2 sin u) (DN) in the R loop
t=mpf(14); L=mpc(1,pi*t)              # opposite side of a long strip
for u in (mpf('0.4'),mpf('1.3'),mpf('2.6')):
    close(Ffun(2,u,L,t,'dd'), cot(u)/2, 1e-9); close(Ffun(2,u,L,t,'dn'), 1/(2*sin(u)), 1e-9)
    close(Ia(u,t,'dd'), 1/(2*sin(u)**2), 1e-9); close(Ia(u,t,'dn'), cos(u)/(2*sin(u)**2), 1e-9)
    for k in ('dd','dn'):
        Ib=T1(2,u,L,t,k)+diff(lambda v:Ffun(2,u,v,t,k),L); assert abs(Ib)<1e-9
print("4 R loop with its PCO on the propagator: zero-mode integrand is 0; F=cot u/2, 1/(2 sin u)")

# 5. no finite part of int du at either end (power pole only), any t
for t in (mpf('0.5'),mpf('1.5')):
    for g in (lambda w:log(E(w,t)), lambda w:lng(w,t)):
        P=lambda u: diff(g,2*u)       # int Q(2u) du = -P/2
        e=mpf('1e-6'); f0=P(e)-1/(2*e); w=2*(pi-e); f1=diff(g,w)+ (1/(2*e))
        assert abs(f0)<1e-4 and (abs(f1)<1e-4 or abs(f1-1/e)<1e-4)
print("5 int_0^pi du of DD and DN integrands has zero finite part at every t")

# 6. exact plumbing of the thesis COO coordinates: wall position T(u)
def wall(al,lt,be,f):
    A1=matrix([[al*lt, al*lt*be],[-be-lt*f, 1-lt*f*be]])
    A2=matrix([[al*lt,-al*lt*be],[ be+lt*f, 1-lt*f*be]])
    M=A2**-1*matrix([[0,-1],[1,0]])*A1
    a,b,c,d=M[0,0],M[0,1],M[1,0],M[1,1]; tr=(a+d)/sqrt(a*d-b*c); k=((abs(tr)-sqrt(tr**2-4))/2)**2
    disc=sqrt((a-d)**2+4*b*c); z1=(a-d-disc)/(2*c); z2=(a-d+disc)/(2*c)
    if abs(z1+be)>abs(z2+be) : z1,z2=z2,z1
    zt=(mpc(0,1)-z1)/(z2-mpc(0,1)); return -log(k), abs(mp.arg(zt))
from mpmath import mpf as _m
for be in (mpf('0.2'),mpf('0.7'),mpf(1),mpf(3)):
    for f in (0,mpf('0.3')):
        lt=mpf(40); al=mpf(10)**6; TT,u=wall(al,lt,be,f)
        close(TT, 2*log(al*lt*sin(u)), 1e-6); close(u, 2*acot(be), 1e-5)
print("6 plumbing: 2 pi T(u) = 2 ln(alpha lambda~ sin u), u = 2 arccot(beta), independent of f: NOT constant")

# 7. wall terms, units of omega.  G=int of the R zero-mode integrand with PCOs on the closed string
def G(u,x,D):   # D='m' mixed, 'i' D(-1)/D(-1)
    return -8*cot(u) if D=='i' else -((4+2*x)*cot(u)+(4-2*x)/sin(u))/2
def W(lt,x,D):
    u0=mp.asin(1/mpf(lt)); return quad(lambda u: cot(u)/pi*G(u,x,D),[u0,0.1,1,2,3,pi-u0])
for lt in (50,400):
    close(W(lt,0,'i'), -8*(2*lt-pi)/pi, 2e-3)
    for x in (0,mpf('0.5'),2): close(W(lt,x,'m'), -(8*lt+4*x*lt-(4+2*x)*pi)/(2*pi), 2e-2)
def kap(lt): b0=1/(2*mpf(lt)); return quad(lambda b:(1-b*b)**2/(b*b*(1+b*b)),[b0,1,1/b0])   # half of (2.114), halved twice
close(kap(300), 4*300-2*pi, 1e-3)
print("7 W_mixed=-(1/2pi)[8 l + 4 x l' -(4+2x)pi]; W_(D(-1)D(-1))=-(8/pi)(2 l - pi); (2.114) integral confirmed")

# 8. independent route: w loop with regulator h.  int du J = -4 pi dh, dh=-h (omega=1)
#    loop = int du int_{T(u)}^oo dt J e^{-2 pi h t}; the C-O diagrams complete the power ends (primitive subtracted)
def loop_w(h,lt,lal,x,T):
    u0=mp.asin(1/mpf(lt))
    J=lambda u:-2*((4+2*x)+(4-2*x)*cos(u))/(4*sin(u)**2)+4*h
    P=lambda u:-G(u,x,'m')
    body=quad(lambda u:J(u)*exp(-2*pi*h*T(u)),[u0,0.1,1,2,3,pi-u0])
    ends=(P(u0)-P(pi-u0)+8*h*u0)*exp(-2*pi*h*T(u0))
    return (body+ends)/(2*pi*h)
lal=mpf(9)
for x in (0,1):
    v=loop_w(mpf('1e-9'),60,lal,x,lambda u:(lal+log(60*sin(u)))/pi)
    close(v, 2-W(60,x,'m'), 1e-5)                       # 2 = d(-2 ln h)
    assert abs(loop_w(mpf('1e-9'),60,lal,x,lambda u:lal/pi)-2)<1e-5   # flat wall: no remainder at all
print("8 w loop = d(-2 ln h) - W; so (measure term W) + (w Jacobian -W) = 0. Flat wall: W=0")

# 9. channel by channel: NS interior with moving cut = +W, R interior = -W, R wall = +W
def interior(s,lt,x):
    u0=mp.asin(1/mpf(lt)); T=lambda u:log(lt*sin(u))/pi
    return quad(lambda u:-s*2*((4+2*x)+(4-2*x)*cos(u))/(4*sin(u)**2)*T(u),[u0,0.1,1,2,3,pi-u0])
for x in (0,1): close(interior(1,80,x),W(80,x,'m'),1e-9); close(interior(-1,80,x),-W(80,x,'m'),1e-9)
print("9 NS: +W from the curved cut, no wall term. R: -W + W = 0")
