"""D351, mixed source disk. Run from this directory with Python, sympy and mpmath."""
from itertools import product
import mpmath as m
import sympy as s

def zero(expr):
    assert s.simplify(expr) == 0, expr

# Bosonised parallel weights. Theta is undotted, gaugino and mixed NS are dotted.
def dot(v, w):
    return sum(a*b for a, b in zip(v,w))
def pair(k):
    return [(s.Rational(i,2),s.Rational(i*k,2)) for i in (1,-1)]

powers=set()
for a,b,c,d in product(pair(-1),pair(-1),pair(-1),pair(1)):
    r=tuple(-sum(z) for z in zip(a,b,c,d))
    if dot(r,r)!=1:
        continue
    # PCO fermion-spin powers, phi charges and twisted i dX factor at y.
    powers.add((dot(r,a)+s.S.Half, dot(r,b)-s.S.Half, dot(r,d)+s.S.Half))
    zero(dot(d,a))
    zero(dot(d,b))
assert powers=={(0,-1,0),(1,-1,0),(0,0,0)}
# Normal vertex at chi-linear displacement, two dotted R spins.
weights=[tuple(s.Rational(i,2) for i in q) for q in product((1,-1),repeat=3)
         if q[0]*q[1]*q[2]==1]
count=0
for b,d in product(weights,repeat=2):
    r=tuple(-sum(z) for z in zip(b,d))
    if dot(r,r)==1:
        count+=1
        zero(dot(r,b)+s.S.Half)
        zero(dot(r,d)+s.S.Half)
assert count==12

a,q,w,z,u,t,y,x=s.symbols("a q w z u t y x",positive=True)
D=(4*a*a-q)/(4*a*a+q)
xx=1-D**2
T=xx/D**2
H=lambda y:(1+y)/(1-y)
mapped=lambda z:1-1/(D*z)
z_second=(D*z-1)/(z-D)
zero(mapped(D)+T)
zero(mapped(1/D))
# Mixed puncture radii on sewn disk including infinity with coordinate -1/z.
radius_0=s.diff(mapped(z_second),z).subs(z,0)/a
radius_inf=s.diff(s.cancel(-1/mapped(z)),z).subs(z,0)/a
zero(radius_0*radius_inf-xx/a**2)
zero(s.diff(xx,q).subs(q,0)-1/a**2)
# X0 angular average as Laurent coefficient in open local coordinate.
y_seam=mapped((2*a+w)/(2*a-w))
zero(s.residue(s.cancel(H(y_seam)/w),w,0)-(2*D-1))
zero(H(1/y)+H(y))
zero(H(y)+1+2/(y-1))
# Scalar part of the ordinary massless strip and its gamma-zero descendant.
p=s.Matrix(2,2,s.symbols("p:4"))
zero((p*p.adjugate()-s.eye(2)*p.det()).norm()**2)
rho=s.symbols("rho",positive=True)
alpha_prime=4*rho**2
# Q V = c0 L V + rho U(p psi), b0 X0 B=rho V(p^# lambda)
zero(rho*rho/alpha_prime-s.Rational(1,4))
# dH = -2 d[1/(y-1)], coefficient of CFT singlet is rho/2.
zero(s.diff(rho*H(y)/2,y)+rho*s.diff(1/(y-1),y))
A=(H(s.S.Half)+H(-2*t))/2
B=(H(s.Integer(2))+H(-t/2))/2
zero(A+B.subs(t,1/t))
zero(A-1-1/(1+2*t))
zero(2*A.subs(t,u**2)/(1+u**2)-s.diff(2*s.sqrt(2)*s.atan(s.sqrt(2)*u),u))

m.mp.dps=55
def hfun(v):
    return (1+v)/(1-v)
def kernel(t):
    return 1/(m.pi*m.sqrt(t)*(1+t))
def sect(t,i):
    pts=(m.mpf('0.5'),-2*t,2*m.mpf(1),-t/2)
    return pts[:2] if i==1 else pts
def mean(fn,args):
    return sum(fn(p) for p in args)/len(args)
def horizontal(t):
    return kernel(t)*(mean(hfun,sect(t,1))-mean(hfun,sect(t,0)))
def primitive(t):
    # Direct xi-eta kernel, units of the joined longitudinal coefficient.
    return kernel(t)*2*(mean(lambda p:1/(p-1),sect(t,1))-mean(lambda p:1/(p-1),sect(t,0)))
delta=2*m.sqrt(2)/m.pi*(m.atan(2)-m.pi/4)
dh=m.quad(horizontal,[.5,1,2])
dv=m.quad(primitive,[.5,1,2])
assert abs(dh-delta)<1e-50 and abs(dv+dh)<1e-50
print("Compact ordinary Ramond conversion variation and wall:",m.nstr(dh,18),m.nstr(dv,18))
for alpha in (m.mpf('2.5'),m.mpf(4)):
    for cut in (1,m.mpf('.63')):
        angle=2*m.atan(m.sqrt(cut)/(2*alpha))
        exact=(4*m.sin(angle)-2*angle)/m.pi
        tmax=m.tan(angle)**2
        direct=m.quad(lambda r:2*(2/m.sqrt(1+r*r)-1)/(1+r*r)/m.pi,[0,m.sqrt(tmax)])
        assert abs(exact-direct)<1e-50
    # Independent check of two unequal displaced-pole cuts.
    L=2*m.log(alpha)
    ql,qr=m.mpf('.61'),m.mpf('.87')
    wall=lambda q:16*alpha**2*q/(4*alpha**2+q)**2
    xl,xr=wall(ql),wall(qr)
    assert xl/(1-xl)<.5 and xr/(1-xr)<.5
    Rl,Rr=m.mpf(2),m.mpf(-3)
    # Auxiliary compact radius product matches both walls; endpoints tested at h>0.
    def nt(h):
        def left(b,end,rs,ro):
            remainder=rs*((b/alpha**2)**h-m.exp(-2*L*h)*end**h)/h
            short=rs*m.exp(-2*L*h)*(1-end**h)/h
            return remainder-short+ro*m.quad(
                lambda v:(v/alpha**2)**h/(1-v),[0,b])
        def centre(v):
            r=(xl+(xr-xl)*(v-xl)/(1-xr-xl))/alpha**2
            return r**h*(Rl/v+Rr/(1-v))
        return left(xl,ql,Rl,Rr)+left(xr,qr,Rr,Rl)+m.quad(centre,[xl,1-xr])
    h=m.mpf('1.e-12')
    assert abs(2*nt(h/2)-nt(h)-L*(Rl+Rr))<m.mpf('1.e-20')
    print('alpha',alpha,'displaced two-wall limit',m.nstr(nt(h),16))
print('PASS spin weights, both actual mixed collars, compact vertical compensation and normal displaced poles')
