"""D388: exact ordinary RR/W/W doubled spin kernels and endpoint tests.
These are compact horizontal spin/ghost correlators, not full string vertices.
"""
import itertools
import sympy as s

S = [v for v in itertools.product((-1, 1), repeat=5) if v.count(-1) % 2 == 0]
dot = lambda a,b: sum(x*y for x,y in zip(a,b))
J = lambda a: 1 if a[0] != a[1] else -1
coc = lambda a,b: sum(a[i]*b[j] for i in range(5) for j in range(i))
u,v,x,y = roots = s.symbols('u v x y', nonzero=True)
pos = [t*t for t in roots]
cross = (x*x-u*u)*(y*y-u*u)*(x*x-v*v)*(y*y-v*v)
den = u*v*x*y*(u+v)*(x+y)*cross
def pairs(m,sign):
    return [(A,B) for A in S for B in S if
            tuple(a+b for a,b in zip(A,B)) == tuple(2*sign if j==m else 0 for j in range(5))]
def kernel(m, a, mixed, sign=1):
    terms = []
    for A,B in pairs(m, sign):
        for C,D in pairs(m, -sign):
            seq=[a,A,B,C,D,tuple(-z for z in a)]
            phase=sum(coc(seq[i],seq[j]) for i in range(6) for j in range(i+1,6))
            # RR tensor components dual to their OPE cocycles; divide W spin norm.
            phase-=coc(A,B)+coc(C,D)+coc(seq[0],seq[-1])
            assert phase % 8 == 0
            p=s.Integer(1)
            for i,w in enumerate(seq[1:-1]):
                assert dot(a,w) % 2 == 0
                p*=roots[i]**(dot(a,w)//2)
                for j in range(i+1,4):
                    n=dot(w,seq[j+1])-1
                    assert n % 4 == 0
                    p*=(pos[i]-pos[j])**(n//4)
            terms.append(p*(J(B)*J(D) if mixed else 1))
    assert len(terms)==64
    return s.factor(sum(terms))
a=(1,1,0,0,0); am=tuple(-z for z in a); a0=(0,)*5
R_D=4*(u-v)*(x-y)*(u*u*v*v+u*u*x*y+u*v*(x*x+2*x*y+y*y)+v*v*x*y+x*x*y*y)/den
R_N=-2*(u*v+x*y)*(4*(u*v+x*y)**2-(u-v)**2*(x-y)**2)/den
for m in range(5):
    for sign in (1,-1):
        r=s.factor((kernel(m,a,True,sign)+kernel(m,am,True,sign))/2)
        assert s.cancel(r-(R_N if m<2 else R_D))==0
        # Each normal plane has identical individual raised-spin results.
        if m>=2:
            assert s.cancel(kernel(m,a,True,sign)-R_D)==0
# Pure spectator comparison: RR polarizations in any real plane.
pure=32*(2*u*u*v*v-u*u*x*x-u*u*y*y-v*v*x*x-v*v*y*y+2*x*x*y*y)/((u*u-v*v)*(x*x-y*y)*cross)
assert s.cancel(kernel(2,a0,False)-pure)==0
for R in (R_D,R_N,pure):
    assert s.cancel(R-R.subs({u:x,v:y,x:u,y:v},simultaneous=True))==0
def collision(R):
    return s.factor(s.cancel(R*(u*u-x*x)*(v*v-y*y)).subs({x:u,y:v}))
pcol=collision(pure); dcol=collision(R_D); ncol=collision(R_N)
assert s.cancel(pcol-32/((u-v)**2*(u+v)**2))==0
assert s.cancel(dcol+8/(u*v*(u+v)**2))==0
assert s.cancel(ncol+4*(u*u-6*u*v+v*v)/(u*v*(u-v)**2*(u+v)**2))==0
# Independent trace projection of the massless NSNS residue.
cos=(u*u+v*v)/(2*u*v)
assert s.cancel(dcol-pcol*(4-4*cos)/8)==0
assert s.cancel(ncol-pcol*(6-2*cos)/8)==0
theta=s.symbols('theta',real=True)
fd=-2/s.cos(theta/2)**2
fn=-1/s.sin(theta/2)**2-2/s.cos(theta/2)**2
Fd=-4*s.tan(theta/2); Fn=2*s.cot(theta/2)-4*s.tan(theta/2)
assert s.simplify((s.diff(Fd,theta)-fd)*s.cos(theta/2)**2)==0
assert s.simplify((s.diff(Fn,theta)-fn)*s.cos(theta/2)**2*s.sin(theta/2)**2)==0
# Symmetric odd endpoint germ: no finite constant in either primitive.
d=s.symbols('d',positive=True)
assert s.limit(Fd.subs(theta,s.pi-d)-Fd.subs(theta,d)+8/d,d,0)==0
assert s.limit(Fn.subs(theta,s.pi-d)-Fn.subs(theta,d)+12/d,d,0)==0
assert s.cancel(R_D).subs(u,v)==0
ddD=s.factor(s.cancel(R_D*(u*u-v*v)).subs(u,-v))
ddN=s.factor(s.cancel(R_N*(u*u-v*v)).subs(u,-v))
assert s.cancel(ddD+16*(x-y)/(x*y*(x*x-v*v)*(y*y-v*v)*(x+y)))==0
assert s.cancel(ddN+16*(x*y-v*v)/(v*x*y*(x*x-v*v)*(y*y-v*v)*(x+y)))==0
t=s.symbols('t',positive=True)
# W-end scaling w~t², area d²w~t³ dt: compact angular directions integrable.
dend=s.limit(s.cancel(t*t*R_D.subs({x:t*x,y:t*y})),t,0)
nend=s.limit(s.cancel(t**3*R_N.subs({x:t*x,y:t*y})),t,0)
assert dend != 0 and nend != 0 and not dend.has(s.oo) and not nend.has(s.oo)
# Compare Agmon pure AA functional radial integrand before exponent.
r=s.symbols('r',positive=True)
# Formula in z,v,w,w* without square roots.
Z,V,W,Y=s.symbols('Z V W Y')
pr=32*(2*Z*V-Z*W-Z*Y-V*W-V*Y+2*W*Y)/((Z-V)*(W-Y)*(W-Z)*(Y-Z)*(W-V)*(Y-V))
assert s.cancel(pr.subs({Z:s.I,V:-s.I,W:s.I*r,Y:-s.I*r})+16*(1+r*r)/(r*(1-r*r)**2))==0
print('PASS: all 5 planes, both charge signs, 64 spin pairs/sector; cocycle powers, pure RR shape, trace residues, FPs and fixed-angle endpoint bounds')
# Fused excited-twist contractions: differentiate the twisted Green kernel
# after square-root parametrization T=tt², Z=zz².
tt,ss,zz,alpha=s.symbols('tt ss zz alpha', positive=True)
dG = alpha*zz/(2*tt*(tt*tt-zz*zz))  # contraction i∂X with exp(iP X), divided by P
assert s.limit(tt*dG,tt,0)==-alpha/(2*zz)
assert s.limit(tt**3*dG,tt,s.oo)==alpha*zz/2
# connected pair -∂T∂S G_N
conn=alpha*(tt*tt+ss*ss)/(4*tt*ss*(tt*tt-ss*ss)**2)
assert s.limit(s.limit(tt*ss**3*conn,tt,0),ss,s.oo)==alpha/4
assert s.cancel((-(alpha/2)*(1/u+1/v))*((alpha/2)*(u+v))/(alpha/4)+alpha*(u+v)**2/(u*v))==0
# Near vanishing invariants, both beta numerators have product -2π;
# reciprocal Gamma(-a_D) starts at -a_D. Thus B=+2π a_D.
A_N,A_D=s.symbols('A_N A_D')
b=A_N-A_D; c=-A_N-A_D
for m,n in [(1,-1),(-1,1)]:
    assert s.simplify((m+b+n+c)/2+A_D)==0
    assert s.simplify((s.gamma(s.Rational(m,2))*s.gamma(s.Rational(n,2))))==-2*s.pi
assert s.limit(s.gamma(1-A_D)**-1,A_D,0)==1
print('PASS: fused endpoint beta denominator, leading coefficient sign, and exact excited-twist contraction')
# Complete compact tangent momentum contraction from the selected plane.
Rpp=kernel(0,a,True); Rmm=kernel(0,am,True)
assert s.cancel(Rpp/R_N-2*u*v/(u*v+x*y))==0
assert s.cancel(Rmm/R_N-2*x*y/(u*v+x*y))==0
mass=s.symbols('mass')
extra1=-mass*(u+v)*(x+y)/(2*x*y)*Rmm/R_N
extra2=-mass*(u+v)*(x+y)/(2*u*v)*Rpp/R_N
assert s.cancel(extra1-extra2)==0
assert s.cancel(extra1+mass*(u+v)*(x+y)/(u*v+x*y))==0
# Vertically raised ghost branch at infinity, unraised dotted r at 0.
rspin=(1,-1,0,0,0)
for m in (2,3,4):
    assert s.cancel(kernel(m,rspin,True)-R_D)==0
for m in (0,1):
    assert s.cancel((kernel(m,rspin,True)+kernel(m,tuple(-z for z in rspin),True))/2-R_N)==0
# rho area factor = rho**2 when using t=log(rho).
rho,th,ps=s.symbols('rho th ps',positive=True,real=True)
# Angular expressions evaluated via exact algebraic samples of roots.
for vals in [(s.Rational(3,5)+s.I*s.Rational(4,5),s.Rational(5,13)+s.I*s.Rational(12,13),s.Rational(3,2)),
             (s.Rational(5,13)+s.I*s.Rational(12,13),s.Rational(4,5)+s.I*s.Rational(3,5),s.Rational(1,2))]:
    U,X,rh=vals; V=s.conjugate(U); X*=s.sqrt(rh); Y=s.conjugate(X)
    coth=(rh+1/rh)/2; cosT=(U**2+V**2)/2; cosP=(X**2+Y**2)/(2*rh)
    dm=coth-(U**2*Y**2+V**2*X**2)/(2*rh)
    dp=coth-(U**2*X**2+V**2*Y**2)/(2*rh)
    ct=(U+V)/2; cp=(X+Y)/(2*s.sqrt(rh)); st=(U-V)/(2*s.I); sp=(X-Y)/(2*s.I*s.sqrt(rh))
    kd=-2*(st/ct)*(sp/cp)*(coth+1+cosT+cosP)/(dm*dp)
    kn=-2*(s.sqrt(rh)+1/s.sqrt(rh))/2*(coth+1-2*st**2*sp**2)/(ct*cp*dm*dp)
    sub={u:U,v:V,x:X,y:Y}
    assert s.simplify(s.expand_complex(rh**2*R_D.subs(sub)-kd))==0
    assert s.simplify(s.expand_complex(rh**2*R_N.subs(sub)-kn))==0
    assert s.simplify(s.expand_complex(extra1.subs(sub)+2*mass*ct*cp/((s.sqrt(rh)+1/s.sqrt(rh))/2)))==0
# Generic fixed angular ratio expansion: cosh and cos even; primitive powers.
ell=s.symbols('ell',positive=True)
T,D,H=2,3,5
Dminus=s.cosh(T*ell)-s.cos((D-H)*ell)
Dplus=s.cosh(T*ell)-s.cos((D+H)*ell)
for end in ('DD','ND'):
    tharg=s.pi-D*ell if end=='DD' else D*ell
    psarg=s.pi-H*ell if end=='DD' else H*ell
    kdcal=-2*s.tan(tharg/2)*s.tan(psarg/2)*(s.cosh(T*ell)+1+s.cos(tharg)+s.cos(psarg))/(Dminus*Dplus)
    kncal=-2*s.cosh(T*ell/2)*(s.cosh(T*ell)+1-2*s.sin(tharg/2)**2*s.sin(psarg/2)**2)/(s.cos(tharg/2)*s.cos(psarg/2)*Dminus*Dplus)
    for expr in (kdcal,kncal):
        expn=s.series(expr,ell,0,0).removeO().expand()
        assert expn.coeff(ell,-3)==0 and expn.coeff(ell,-1)==0
print('PASS: pure tangent completion, actual vertical spin shift, radial area kernels and fixed-ratio even corner powers')
# Same mixed real-axis rays and common screen.
An,Bn=s.symbols('An Bn')
fprod=(An*(1/u+1/v)+Bn*(1/x+1/y))*(An*(u+v)+Bn*(x+y))
assert s.cancel(fprod.subs({x:u,y:v})-(An+Bn)**2*(u+v)**2/(u*v))==0
assert s.cancel((ncol+dcol)/2-pcol*(5-3*cos)/8)==0
# Check invariant and physical screen diagonal tensor from explicit null rays.
p=s.Matrix([An,s.I*An]+[0]*8); k=s.Matrix([Bn,-s.I*Bn]+[0]*8)
Pdot=p.dot(k)
assert s.expand(p.dot(p))==s.expand(k.dot(k))==0 and Pdot==2*An*Bn
assert s.simplify(p*k.T+k*p.T-Pdot*s.eye(10)+Pdot*s.diag(0,0,*([1]*8)))==s.zeros(10)
# Exact real-axis multiplier check at one algebraic complex radius.
U=s.Rational(3,5)+4*s.I/5; V=s.conjugate(U)
X=s.sqrt(2)*(s.Rational(5,13)+12*s.I/13); Y=s.conjugate(X)
ct=(U+V)/2; cp=(X+Y)/(2*s.sqrt(2))
assert s.simplify(s.expand_complex(fprod.subs({u:U,v:V,x:X,y:Y})/4-(An**2*ct**2+Bn**2*cp**2+2*An*Bn*ct*cp*(s.sqrt(2)+1/s.sqrt(2))/2)))==0
print('PASS: common mixed null rays, real collinear twist correction and 5DD+3ND collision tensor')
