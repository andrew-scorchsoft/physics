"""Explicit lowest-degree integrals, boundary terms, and degree table."""
import sympy as sp, mpmath as mp, itertools
b,s,c,p=sp.symbols('beta s c p',positive=True)
def vol(d): return 2*sp.pi**sp.Rational(d,2)/sp.gamma(sp.Rational(d,2))/(2*sp.pi)**d
rad=lambda d,f: sp.simplify(vol(d)*sp.integrate(p**(d-1)*f,(p,0,sp.oo)))
I4=rad(4,sp.exp(-b*p**2)/p**2); I6=rad(6,sp.exp(-b*p**2)/p**2); I10=rad(10,sp.exp(-b*p**2)/p**2)
assert sp.simplify(I4-1/(16*sp.pi**2*b))==0 and sp.simplify(I6-1/(128*sp.pi**3*b**2))==0
print('33 scalar exchange / wbar w phi^2 loop, and <lam c> gamma chain: ',I4)
print('33 photon exchange int p_m p_n/p^2 = delta_mn *',sp.simplify(rad(4,sp.exp(-b*p**2))/4))
print('closed exchange onto D3 (R^6):',I6,'; D(-1) self (R^10):',I10)
# end-of-moduli terms
for d in (4,6,10): 
    B=rad(d,sp.exp(-(b+s)*p**2)); assert sp.limit(B,s,sp.oo)==0; print('boundary s->oo in d=%d ~'%d,sp.simplify(sp.limit(B*s**(sp.Rational(d,2)),s,sp.oo)),'s^-%s'%sp.Rational(d,2))
B=rad(4,sp.exp(-(b+s)*p**2)/p**2); assert sp.limit(B,s,sp.oo)==0; print('same with one extra 1/p^2 (gamma chain):',B)
# p^2 * 1/p^2 = 1 without delta: cut out |p|<r, flux of grad(1/p^2 * p_m) type terms
r=sp.symbols('r',positive=True); assert sp.limit(2*sp.pi**2*r**3/r**2,r,0)==0; print('flux of p/p^2-type current through small S^3 -> 0: no delta(p)')
# chi dependence of closed exchange is entire
q=sp.symbols('q',positive=True); J=sp.integrate(1/(64*sp.pi**3)/t**3*sp.exp(-q/(4*t)),(t:=sp.Symbol('t',positive=True),b,sp.oo)) if False else None
t=sp.Symbol('t',positive=True); cl=sp.integrate(sp.exp(-q/(4*t))/(4*sp.pi*t)**3,(t,b,sp.oo)); ser=sp.series(sp.simplify(cl),q,0,3); print('R^6 exchange at separation chi^2=q:',sp.simplify(cl)); print('  series',ser); assert not ser.has(sp.log)
# three-leg D3 vertex with no numerators at all
mp.mp.dps=15
v=mp.quad(lambda a:mp.quad(lambda bb:1/((a+bb)*(a*bb+a+bb)),[1,10,mp.inf]),[1,10,mp.inf])  # c integral done: int_1^oo dc/(ab+bc+ca)^2
print('two-momentum tree int d4p d4q e^-(...)/(p^2 q^2 (p+q)^2) finite:',v*mp.pi**4/(2*mp.pi)**8)
assert mp.isfinite(v)
# open-closed mixing chain with worst numerator-free form in the brief's class (w wbar)-33-closed-D(-1)
g=lambda A,Bq: 0
val=mp.quad(lambda x:mp.quad(lambda y:1/((1+x+y)**2*(1+y)**3),[0,mp.inf]),[0,mp.inf]); assert mp.isfinite(val); print('33-closed mixing chain 1/(p^2(p^2+q^2)) over R^4xR^6 finite:',val)
# homogeneity table: k = dim Y + dim Z - d_bulk + n/2
op={'C':(0,1),'A':(1,0),'lam':(sp.Rational(3,2),0),'B':(2,0),'lam*':(sp.Rational(5,2),-1),'A*':(3,-1),'C*':(4,-2)}
best=min((dy+dz-4+sp.Rational(gy+gz,2),y,z,gy+gz) for (y,(dy,gy)),(z,(dz,gz)) in itertools.product(op.items(),repeat=2) if gy+gz>=0)
print('open worst homogeneity (bound, symmetry ignored):',best,'IR degree',4+best[0]); assert 4+best[0]>0
cl_={'b0':(2,2),'eps':(sp.Rational(7,2),1),'xi':(3,1),'h':(4,0),'psi':(sp.Rational(9,2),0),'FRR':(5,0)}
best=min((dy+dz-10+sp.Rational(gy+gz,2),y,z,gy+gz) for (y,(dy,gy)),(z,(dz,gz)) in itertools.product(cl_.items(),repeat=2))
print('closed worst:',best,'IR degree on R^6 (D3 end):',6+best[0],' on R^10:',10+best[0]); assert 6+best[0]>0
for n in range(1,8): assert 6*n-2*(2*n-1)>0
print('n D3 tadpoles joined by cubic sphere tree with no numerators: degree 6n-2(2n-1)=2n+2>0')
# relative-weight-2 diagrams
print('\nrelative weight 2 classes (weight, power of g, min IR degree)')
T=[('disk wbar w phi(0) x2, chi^2(wbar w)^2, one 33 propagator','6/g',2),
   ('disk chain (wbar w)^3, two 33 propagators (phi or A, A: p^2 numerators)','6/g',4),
   ('disk (wbar w)^3 through a D3 cubic vertex, numerator ignored','6/g',2),
   ('annulus wbar w phi phi (or A,c) 33 loop','2',2),
   ('annulus lam-C gamma loop: w* C w with wbar mu lam','2 (odd antifield)',2),
   ('annulus closed exchange, D3 end: chi^2, wbar w, lam* gamma','2',4),
   ('annulus closed exchange, D(-1) end','2',8),
   ('annulus 33-closed mixing','2',6),
   ('D3 p=0 class gamma F (lam_D3 constant)','(9/2-1/2)/g = leading','not an integral: P0')]
for x in T: print('  ',x)
# log requires degree 0 after expansion: an extra wbar w on a 33 line costs its own d^4p/p^2
assert all(4*n-2*n>0 for n in range(1,10))
