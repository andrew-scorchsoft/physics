"""First order in matter: dA at fixed V3/V4 against K=2pi int w T00, l=0 metrics. Exact polynomials."""
import sympy as S, random
t,r=S.symbols('t r'); random.seed(3); w=(1-r**2)/2; phi=((1-t)**2-r**2)/4; I=S.integrate
def lhs_rhs(Phi,mm,om):
    # h = -2Phi dt^2 + 2(m/r) dr^2 + 2 om eta ; edge fixed r=1,t=0 ; R=1
    G00=2*S.diff(mm,r)/r**2; Grr=2*S.diff(Phi,r)/r-2*mm/r**3
    # full linear Einstein tensor for these: angular part from the linearised Bianchi identity / direct formula
    a=mm/r
    Gang=S.diff(Phi,r,2)+S.diff(Phi,r)/r-S.diff(a,r)/r-S.diff(a,t,2)
    lap=S.diff(om,r,2)+2*S.diff(om,r)/r; box=lap-S.diff(om,t,2)
    G00o=-2*(S.diff(om,t,2)+box); tr=(-G00+Grr+2*Gang)+6*box
    G=S.expand(G00+G00o); T=S.expand(S.simplify(tr))          # both times 1/(8 pi)
    K=2*S.pi*I(S.expand(w*G.subs(t,0)*r**2),(r,0,1))*4*S.pi/(8*S.pi)
    dA=8*S.pi*om.subs({t:0,r:1})
    dV3=4*S.pi*I(S.expand(r**2*(a+3*om).subs(t,0)),(r,0,1))
    V=4*S.pi*I(S.expand(r**2*I(S.expand(Phi+a+4*om),(t,-(1-r),1-r))),(r,0,1))
    for sg in (1,-1):   # cone height u: u' = -(a-Phi) on ray t=sg(1-r), conformal part drops
        f=S.expand((a-Phi).subs(t,sg*(1-r))); q=S.symbols('q')
        V+=4*S.pi*I(S.expand(f*r**3/3),(r,0,1))
    trc=I(S.expand(r**2*I(S.expand(phi*T),(t,0,1-r))),(r,0,1))+I(S.expand(r**2*I(S.expand(phi.subs(t,-t)*T),(t,-(1-r),0))),(r,0,1))
    trc=4*S.pi*trc/(8*S.pi)
    return S.simplify(-(dA-2*dV3)/4-K), S.simplify(-(dA-3*V)/4-K), S.simplify(-2*S.pi*trc)
rp=lambda lo:sum(random.randint(-3,3)*r**(2*i+lo)*t**j for i in range(3) for j in range(4))
for k in range(6):
    A3,A4,pr=lhs_rhs(rp(2),rp(3),rp(0)); print('V3: -dA/4-K =',A3,'| V4: -dA/4-K =',A4,'| -2pi int phi T =',pr)
H=S.symbols('H'); print('de Sitter:',lhs_rhs(S.Integer(0)*t,0*r,-H**2*(r**2-t**2)/4), 'K=',2*S.pi*4*S.pi*3*H**2/(8*S.pi)*I(w*r**2,(r,0,1)))
print('uniform dust, T=-rho: -2pi int phi T / K =',S.nsimplify((2*2*S.pi*4*S.pi*I(S.expand(r**2*I(S.expand(phi),(t,0,1-r))),(r,0,1)))/(2*S.pi*4*S.pi*I(w*r**2,(r,0,1)))))
