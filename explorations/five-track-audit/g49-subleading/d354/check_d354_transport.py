import sympy as S
import mpmath as mp
x,y,L,M,a,b,c,d = S.symbols('x y L M a b c d')
N=a+b*x+c*y+d*x*y
F=S.exp(-L*x-M*y)*N
res=S.diff(F,x,y).subs({x:0,y:0})
assert S.expand(res-(d-L*c-M*b+L*M*a))==0
assert S.diff(S.exp(-L*x)*a*x,x).subs(x,0)==a
# analytic short and long finite parts exactly complementary for N=a*x.
assert S.series(a*(1-S.exp(-L*x)),x,0,1).removeO()==0
# verify finite log for decaying epsilon.
mp.mp.dps=40
for ll in (.3,2.,11.):
    for mu in (.5,3.):
        v=mp.mpf('1e-12')
        fp=mp.e1(ll*v)+mp.log(v/mu**2)
        expected=-mp.euler-mp.log(ll*mu**2)
        assert abs(fp-expected)<mp.mpf('2e-11')
# exact finite-cut derivative bound on a complex disk via integral.
for z in (.2+.3j,-.4+.8j,1+1j):
    ll=2.0
    for m in range(6):
        derivative=mp.quad(lambda s:(-s)**m*mp.exp(-s*z),[0,ll])
        bound=ll**(m+1)*mp.exp(ll*abs(z.real))/(m+1)
        assert abs(derivative)<=bound
print('finite long matching jets, logarithmic constant and finite-cut derivative bound pass')
# Actual scalar two-tube finite coefficient, unequal stubs.
mp.mp.dps=45
T1,T2=map(mp.mpf,('0.7','2.3'))
A1,A2,B=map(mp.mpf,('0.3','1.1','0.8'))
def coefficients(T1,T2,A1,A2,B):
    a0=T1/(T1+T2)
    f=lambda a:a*A1+(1-a)*A2+a*(1-a)*B
    R=lambda a:max(T1/a,T2/(1-a))
    def fun(a):
        if a in (0,1): return mp.mpf(0)
        w=f(a)
        if not w: return mp.mpf('0')
        return w*(mp.log(w*R(a))+mp.euler-1)
    J=mp.quad(fun,[0,a0,1])
    return J,(A1+A2)/2+B/6,a0,f,R
J,F,a0,f,R=coefficients(T1,T2,A1,A2,B)
for q in ['1e-5','1e-7','1e-9']:
    x=mp.mpf(q)
    def fn(a):
        if a in (0,1): return mp.mpf(0)
        z=x*f(a)*R(a)
        return mp.exp(-z)/R(a)-x*f(a)*mp.e1(z)
    I=mp.quad(fn,[0,a0,1])
    Jx=(I-1/(2*(T1+T2)))/x-mp.log(x)*F
    assert abs(Jx-J)<50*x*(1+abs(mp.log(x)))
# exact cut derivative by symmetric finite differences
ep=mp.mpf('1e-8')
Jplus=coefficients(T1*mp.exp(ep),T2,A1,A2,B)[0]
Jminus=coefficients(T1*mp.exp(-ep),T2,A1,A2,B)[0]
assert abs((Jplus-Jminus)/(2*ep)-mp.quad(f,[0,a0]))<mp.mpf('1e-14')
J2=coefficients(T1,T2,A1,A1,0)[0]
assert abs(J2-A1*(mp.euler+mp.log(A1*(T1+T2))))<mp.mpf('1e-35')
print('unequal two-tube scalar finite coefficient and split derivatives pass')
