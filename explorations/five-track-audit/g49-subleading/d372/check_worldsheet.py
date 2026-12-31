import sympy as S
import mpmath as mp
I=S.eye(2)
sig=[S.Matrix([[0,1],[1,0]]),S.Matrix([[0,-S.I],[S.I,0]]),S.diag(1,-1)]
h,j,s=S.symbols('h j s', real=True)
K=h*I+j*sig[2]
P=K.inv()
def summat(lst): return sum(lst,S.zeros(2))
ex=summat([a*P*a for a in sig]).applyfunc(S.simplify)
se=summat([a*S.trace(a*P) for a in sig]).applyfunc(S.simplify)
def zero(m): return all(S.simplify(x)==0 for x in m)
assert zero(ex-(3*h*I+j*sig[2])/(h*h-j*j))
assert zero(se+2*j*sig[2]/(h*h-j*j))
assert zero(ex+se-(S.trace(P)*I+P))
def A(X): return S.trace(X)*I+X
F=-s*I+s*s*K/2-s**3*K*K/6
assert zero(A(F)-(-3*s*I+s*s*(3*h*I+j*sig[2])/2-s**3*(3*(h*h+j*j)*I+2*h*j*sig[2])/6))
assert zero(A(F).diff(j).subs({h:0,j:0})-s*s*sig[2]/2)
assert zero(A(F).diff(j,2).subs({h:0,j:0})+s**3*I)
mp.mp.dps=50
for hh,jj in [(mp.mpf('0.1'),mp.mpf('0.07')),(mp.mpf('1e-20'),mp.mpf('0.999')*mp.mpf('1e-20')),(mp.mpf('0.05'),mp.mpc(0,'0.1'))]:
    ss=mp.mpf('2.4')
    for k in [hh+jj,hh-jj]:
        v=mp.expm1(-ss*k)/k
        q=-mp.quad(lambda x:mp.exp(-x*k),[0,ss])
        assert abs(v-q)<mp.mpf('1e-46')
        assert abs(v)<=ss*mp.exp(ss*abs(k))
# The primitive with the exact matter descendant norm.
x,d,Aa,B,q=S.symbols('x d A B q',positive=True)
assert S.simplify(S.diff(-x**(-1-2*d)/4,x)-(1+2*d)*x**(-2-2*d)/4)==0
# Relative factor expansion after extracting the pole.
assert S.simplify(S.diff((1+B*q)**(-1-2*d),q).subs(q,0)+(1+2*d)*B)==0
print('D372 two mixed sew orderings, entire finite subtraction and identity collar passed.')
