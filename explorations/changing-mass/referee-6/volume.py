"""Interval volume between comoving events in flat FRW, from scratch (exact series).
ds^2=a^2(eta)(-d eta^2+dx^2); a(eta)=1+H eta+(1+A)H^2 eta^2/2+..., A=a''a/a'^2 in proper time.
V = int a^D(eta) w_d r^d d eta, r = conformal time to the nearer tip (tips at -+L)."""
import sympy as sp
n,L,H,A,b,T,e=sp.symbols('n L H A b T e',positive=True)
def cut(x,k): x=sp.expand(x); return sum(x.coeff(e,j)*e**j for j in range(k))
a=lambda x:1+H*e*x+(1+A)*H**2*e**2*x**2/2+b*e**3*x**3
tau=sp.integrate(sp.expand(a(n)),(n,-L,L))              # proper time between the tips
for d,w,name in((1,2,'2D'),(3,4*sp.pi/3,'4D')):
    D=d+1; f=cut(a(n)**D,4)
    V=w*(sp.integrate(sp.expand(f*(L+n)**d),(n,-L,0))+sp.integrate(sp.expand(f*(L-n)**d),(n,0,L)))
    flat=w*2*L**D/D                                      # V in flat space for conformal height 2L
    k=flat/(2*L)**D                                      # V_flat = k tau^D
    q=sp.series(sp.expand(V)/(k*tau**D),e,0,4).removeO()
    q=sp.expand(sp.simplify(q)); rel=sp.factor(q.coeff(e,2)/L**2/4)   # tau=2L at lowest order
    print(name,'V_flat =',k,'tau^%d'%D,'; order-1 and order-3 terms:',q.coeff(e,1),q.coeff(e,3))
    R=2*A*H**2 if d==1 else 6*(A+1)*H**2; Ric=-(D-1)*A*H**2
    gs=-sp.Rational(D,24*(D+1)*(D+2))*R+sp.Rational(D,24*(D+1))*Ric
    c=sp.factor(rel/D/H**2)
    print('  V/V_flat-1 = tau^2 *',rel,'; equals Gibbons-Solodukhin (73):',sp.simplify(gs-rel)==0)
    print('  tau_V/tau = 1 + c H^2 tau^2, c =',c,
          {m:c.subs(A,v) for m,v in(('de Sitter',1),('a~t^1/2',-1),('a~t^2/3',-sp.Rational(1,2)),('a~t',0))})
