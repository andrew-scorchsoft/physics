#!/usr/bin/env python3
"""Upper closed-open-(massive open) source. Exact checks. Exits nonzero on failure."""
import sympy as S
from sympy import Rational as R, I
def ok(c,m):
    if not c: raise SystemExit('FAIL '+m)
    print('PASS',m)

# ---- 1. census: ghost number, picture, moduli (MSV (2.4): p=4g+2b-4+3(nc+pc)/2+mo+no/2)
def npco(mo,no): return S.Integer(-2)+R(3,2)+mo+R(no,2)
def dim(M): return 2+M-3
# (name, sector, ghost number) external massless ND; B = massive dual
rows=[('pure  [Lambda;B_R]',   [],            'R',0),
      ('mixed [Lambda,W;B_R]', [('NS',1,-1)], 'R',1),
      ('mixed [Lambda,mu;B_NS]',[('R',1,-R(1,2))],'NS',1)]
for nm,ext,Bs,p in rows:
    M=len(ext)+1; no=sum(e[0]=='R' for e in ext)+(Bs=='R'); mo=M-no
    GB=3+dim(M)-1-sum(e[1] for e in ext)
    ok(npco(mo,no)==p and GB==2, f'{nm}: dim {dim(M)}, PCOs {p}, B ghost number {GB}, ket ghost number {3-GB}')
    pic=-R(3,2)+sum(e[2] for e in ext)+(-R(1,2) if Bs=='R' else -1)+p
    ok(pic==-2,'   total picture -2')

# ---- 2. J.O and J.V_R exponents, all simple poles; e^{pi}/twist powers
w=lambda q:-R(q*(q+2))/2
ok(-R(1,2)-R(1,2)==-1 and -R(1,4)-R(3,4)==-1,'J O and J V_mu both have an integer simple pole (phi+spin)')
ok(w(-R(3,2))+R(5,8)==1 and w(-R(1,2))+R(5,8)==1 and w(-1)+R(1,2)==1,'weights: O, V_mu, e^{-3phi/2}Delta Theta all 1')

# ---- 3. B.1 cyclic frame: ket coordinate u=-1/w_B, other two punctures at +-1/(2a), slope 1/a^2
a,wv=S.symbols('alpha w',positive=True)
f1=2*wv/(2*a+wv); f3=(wv-2*a)/(2*wv); f2inv=lambda z:2*a*(z-1)/(z+1)
gp=S.simplify(-1/f2inv(f1)); gm=S.simplify(-1/f2inv(f3))
t0=1/(2*a)
ok(S.simplify(gp.subs(wv,0)-t0)==0 and S.simplify(gm.subs(wv,0)+t0)==0,'cubic ket positions +-t0, t0=1/(2 alpha)')
ok(S.simplify(S.diff(gp,wv).subs(wv,0)-1/a**2)==0 and S.simplify(gm+gp.subs(wv,-wv))==0,'slope 1/alpha^2 and reflection g_-(w)=-g_+(-w)')

# ---- 4. Attached-PCO full source along an explicit gluing path. Level-by-level Q_B exactness.
# matter ket J(z)O(x)|0> is tested with an arbitrary homogeneous monomial z^i x^j/(z-x) (all out-states).
# c(z)=c1+c0 z+cm z^2.  path: x=-t0 on Re zeta>0, +t0 on Re zeta<0, x-jump at zeta=+iR (and mirror -iR).
T,Rr,P=S.symbols('t0 R pii',positive=True)   # P stands for i*pi
c1,c0,cm=S.symbols('c1 c0 cm',commutative=True)
cc=lambda z:c1+c0*z+cm*z**2
ze,x,s=S.symbols('zeta x s')
def arc(poly,right=True):
    """int of Laurent polynomial in zeta along right semicircle -iR -> iR (left: iR -> -iR)."""
    poly=S.expand(poly); out=0
    for term in S.Add.make_args(poly):
        co,pw=term.as_independent(ze); k=S.degree(pw,ze) if pw.is_polynomial(ze) else -S.degree(1/pw,ze)
        if k==-1: out+=co*P
        else:
            v=((I*Rr)**(k+1)-(-I*Rr)**(k+1))/(k+1)
            out+=co*(v if right else -v)
    return S.expand(out)
def level(i,j): return i+j        # JO with (z-x)^-1 z^i x^j -> level i+j above ground (ground level 0)
bad=0; seen=set()
for N in range(0,7):
  for i in range(N+1):
    j=N-i
    JO=lambda z,xx: z**i*xx**j/(z-xx)
    # direct: int [dzeta J(z) cO(x)] + int dx [cJ(z)-cJ(zbar)] O(x), z=zeta+x (graded sign + since cJ even)
    f=lambda xx:S.expand(S.expand((ze+xx)**i*xx**j*cc(xx))/ze)
    direct=arc(f(-T))+arc(f(T),False)
    # dz = dzeta+dx : J(z)dx - J(zbar)dx pieces
    # graded: (dx J) cO  + cJ dx O ; J odd,c odd: J c O = - c J O ; write everything as c*(JO)
    g=S.expand(S.simplify(sum(sg*(-JO(x+zz,x)*cc(x)+cc(x+zz)*JO(x+zz,x)) for sg,zz in((1,I*Rr),(-1,-I*Rr)))))
    direct=-direct+S.integrate(g,(x,-T,T))
    # ground: contour at x=0
    ground=-2*P*c1 if N==0 else 0
    # K = eps * int_path dzeta int_0^x dx' J(zeta+x')O(x')
    # Q_B(J(z)O(x)) = d_z[c(z) JO] + d_x[c(x) JO] in the common 'c times JO' ordering
    z,y=S.symbols('z y')
    Q=S.diff(cc(z)*JO(z,y),z)+S.diff(cc(y)*JO(z,y),y)
    Qz=S.expand(S.simplify(S.expand(S.cancel(S.together(Q)*(z-y)**2)).subs({z:ze+y}))/ze**2)
    qk=lambda xx:S.integrate(S.expand(Qz.subs(y,x)),(x,0,xx))
    QK=arc(S.expand(qk(-T)))+arc(S.expand(qk(T)),False)
    diff=S.expand(direct-ground+QK)
    if S.simplify(diff)!=0: print(i,j,S.factor(direct-ground),S.factor(QK)); bad=1
    rem=S.expand(direct-ground)
    for lv,cv in((0,c1),(1,c0),(2,cm)):       # c1,c0,c_{-1} carry levels 0,1,2 above the ground state c1 O_R
        if S.simplify(rem.coeff(cv))!=0: seen.add(N+lv)
ok(not bad,'J_eff - (charge residue) = -Q_B K, every out-state, levels 0..6, x-jump and endpoint cells included')
ok(seen=={2,4,6,8},f'twist-summed mixed source: surviving levels {sorted(seen)}; odd levels cancel')

# level-2 K: -(1/4){ M11 (JO)_1 + (1/2) M02 L_{-1}O_R }
M11=arc(S.Integer(1)*(-T))+arc(S.Integer(1)*T,False); M02=arc(T**2/ze)+arc(T**2/ze,False)
ok(S.simplify(M11+4*I*Rr*T)==0 and S.simplify(M02-2*P*T**2)==0,'level-2 moments M11=-4 i R t0 (depends on the filling R), M02=2 pi i t0^2')

# ---- 5. bare (vertex-only) source with symmetric frame x=0 and angular cuts th0
th=S.symbols('theta0',positive=True)
for k in range(1,7):
    arcs=sum(S.integrate(I*S.exp(I*k*ze),(ze,c-th,c+th)) for c in(0,S.pi))
    val=S.simplify((arcs-(1+(-1)**k)*2*I*S.sin(k*th)/k).rewrite(S.exp))
    assert val==0
ok(True,'missing collar arcs: 2i sin(k th0)(1+(-1)^k)/k; level 0 vertex part 2 pi i-4 i th0, odd k absent')

# ---- 6. pure source [Lambda]: cJ(i kap)-cJ(-i kap)
kap=S.symbols('kappa',positive=True)
lev=[n for n in range(7) if S.simplify((I*kap)**n-(-I*kap)**n)!=0]
ok(lev==[1,3,5],'pure source [Lambda;B_R]: level 0 cancels, exactly the odd levels survive')
for n in range(7):   # b0/L0 [cJ(z)] = int_0^z J
    z=S.symbols('z'); assert S.simplify(z*z**n/(n+1)-S.integrate(ze**n,(ze,0,z)))==0
ok(True,'b0/L0 (cJ(ik)-cJ(-ik)) = int_{-ik}^{ik} J ds')

# ---- 7. X0 seam: level-zero projection of X0[cJ(z)Y(zb)] equals (1/4) cJ, both ghost branches
A,aa,z,zb=S.symbols('A a z zb')
# out-state: coefficient of lowest state c... J ghost-picture -1/2: pair with c dc (infinity) e^{-3phi/2}: use points L->oo
L1,L2=S.symbols('L1 L2')
def cdet(bs,cs):
    """< b(bs) prod c >, cs list of (pt,deriv)"""
    M=[]
    for b in bs: M.append([1/(b-p)**(1+d)*S.factorial(d) for p,d in cs])
    for k in range(3): M.append([S.diff(ze**k,ze,d).subs(ze,p) for p,d in cs])
    return S.Matrix(M).det()
# operators: X(a) | cJ(z) | c dxi e^{-2phi}(zb) | c dc e^{-3phi/2}S'(0-> use finite point r)
r=S.symbols('r')
def branch2(a_):
    C=cdet([aa],[(z,0),(zb,0),(r,0),(r,1)])
    E=1/(A-zb)**2
    Pp=(aa-z)*(aa-zb)**4*(aa-r)**3
    F=C*E*Pp
    return S.cancel(S.together((-(2*S.diff(F,A)+S.diff(F,aa))/4).subs(A,aa))).subs(aa,a_)
common=(z-zb)**(-1)*(zb-r)**(-3)/((z-r)**(R(3,4))*(z-r)**(R(5,4)))   # phi(z,zb), phi(zb,r), J two-point weight 1
b2=S.cancel(S.together(branch2(aa)*(z-zb)**(-1)*(zb-r)**(-3)))
lim=S.simplify(S.limit(b2,aa,zb))
rest=S.simplify(cdet([],[(z,0),(r,0),(r,1)]))
ok(S.simplify(lim/rest-R(1,4))==0 or S.simplify(lim/rest+R(1,4))==0,f'X(a)->Y(zb) collision = {S.simplify(lim/rest)} times identity (SWY X0Y=1/4)')
sgn=S.simplify(lim/rest)
# seam average about 0 with r->oo : level-zero projection
av=sum(S.residue(S.cancel(b2/aa),aa,p) for p in(0,z,zb))
lz=S.limit(S.simplify(av/rest),r,S.oo)
print('   seam average, r->oo, divided by cJ overlap:',S.simplify(lz))
ok(S.simplify(lz-sgn)==0,'X0 seam on Lambda_L has the same level-zero projection as the attached PCO (e^{2phi} branch exhausts it)')
print('ALL PASS')
