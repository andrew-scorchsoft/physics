"""Finite relative picture wall on a compact part of the DD-only degeneration."""
import sympy as s
import mpmath as mp
a,v,w,z,y,u,t=s.symbols("a v w z y u t")
# b(y) paired with c(z)c(w)c(0)c(infty), up to a common orientation.
bc=w/(y-z)-z/(y-w)+(z-w)/y
assert s.factor(bc-z*w*(z-w)/(y*(y-z)*(y-w))) == 0
xi=lambda x:1/(x-a)-1/(x-w)
G=xi(v)/(y-w)**2-xi(y)/(v-w)**2
assert s.factor(G-(w-a)**2*(y-v)/((v-a)*(y-a)*(v-w)**2*(y-w)**2)) == 0
# e^phi psi(v) spin trace, then factors from -2 at w and +2 at y.
base=v*(z+u)/(z*u*(z-u))
R=base*(v-w)**2/((z-w)*(u-w)*w**2)
Y=(y-z)*(y-u)*(y-w)**4*y**2/(y-v)**2
full=s.cancel(bc*R*Y*G)
assert full.subs(y,u) == 0
first=s.factor(s.diff(full,y).subs(y,u))
assert s.factor(first-v*(w-a)**2*(u+z)/(w*(u-a)*(v-a)*(z-u)*(u-v))) == 0
odd=s.factor((first-first.xreplace({z:w,w:z})).subs({w:a-t,z:a+t})/v)
normal=-2*(-a*a+2*a*u+t*t+u*u)/((a*a-t*t)*(u-a)*(v-a)*(u-v)*((u-a)**2-t*t))
assert s.factor(odd-t**3*normal) == 0
print("wall divided by t^3 at the origin:", s.factor(normal.subs(t,0)))
mp.mp.dps=30
# Test the ordered, subtracted expression against the analytic v integral.
def compact(eps):
    a=-1
    t=1j*eps
    def wall(u,v):
        def one(z,w):
            return (w-a)**2*(u+z)/(w*(u-a)*(v-a)*(z-u)*(u-v))
        return (one(a+t,a-t)-one(a-t,a+t))/t**3
    def reduced(u):
        h=lambda v:mp.log(abs((v-a)/(u-v)))
        return (-2*(-a*a+2*a*u-eps**2+u*u)*(h(-mp.mpf('.25'))-h(-mp.mpf('.5')))/
                ((a*a+eps**2)*(u-a)**2*((u-a)**2+eps**2)))
    val=mp.quad(reduced,[-4,-3])
    if eps:
        direct=mp.quad(lambda u: mp.quad(lambda v: wall(u,v),[-.5,-.25]),[-4,-3])
        assert abs(val-direct)<mp.mpf('1e-23')
    assert val<0
    print("eps",eps,"integral / t^3",mp.nstr(val,18))
    return val
ref=compact(mp.mpf('0'))
errors=[ref-compact(mp.mpf(x)) for x in ('.03','.003')]
assert 99 < errors[0]/errors[1] < 101
X,Y,eps=s.symbols('X Y eps', positive=True)
corner=(t**3*normal).subs({u:a-eps*X,v:a+eps*Y,t:s.I*eps})*(-eps**2)
print("continued corner limit",s.factor(s.limit(corner,eps,0)))
assert s.factor(s.limit(corner,eps,0)+4*s.I/((1+X**2)*(X+Y)*X*Y))==0
d=s.symbols('d', positive=True)
valid=(t**3*normal).subs({u:a-d*X,v:a+d*Y,t:s.I*d**2})*(-d**2)/d**3
assert s.factor(s.limit(valid,d,0)+4*s.I/(X**3*Y*(X+Y)))==0
limit=(2*mp.log(2)-mp.mpf('.5'))/24
assert abs(mp.quad(lambda x:mp.log1p(x/2)/x**4,[2,mp.inf])-limit)<1e-24
print("allowed collar limit divided by -4i delta^3",limit)
