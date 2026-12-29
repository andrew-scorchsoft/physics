"""H2: limits on A=alpha^2 against c_s, the self-consistency ratio N, and two checks."""
import numpy as np, sympy as sp
from scipy.optimize import brentq
c=2.998e8; H=67.4e3/3.0857e22; yr=3.156e7; Om=0.69; w=1.234e-3
cas=1.2e-5; sun=2.4e-7; psr=1.6e-9; dp=1.3e-4
print('c_s   Cassini  Sun-spin  pulsars  dbl-pulsar-decay  w/c_s')
for cs in [1,.99,.9,.5,.3,.1,.03,.01]:
    e=cs**-2-1; f=lambda L:np.inf if e<1e-12 else L/(e-L)
    print(f'{cs:5} {cas:.1e} {f(sun):.1e} {f(psr):.1e} {6*dp*cs**5:.1e} {w/cs:.3f}')
print('crossings: Sun-spin=Cassini at c_s=',(1+sun/cas)**-.5,'pulsar=Cassini',(1+psr/cas)**-.5)
g_dot=2.4e-14/yr
print('Gdot: alpha^2(1+w_de) <',(g_dot/H)**2/(2*3*Om))
print('N/(alpha2/(1+w_de)) and alpha2 ceiling for N=1')
for n,g in [('1 AU',5.93e-3),('Neptune',6.6e-6),('Sun surface',274.),('neutron star',1.9e12)]:
    r=(g/(c*H))**2/(3*Om); print(f'{n:13} {r:.1e} {1/r:.1e}')
for n,gr in [('1 AU',5.93e-3/1.496e11),('Moon orbit, Earth field',2.7e-3/3.84e8)]:
    r=gr/H**2/(6*Om); print('braiding N3/(|alpha1|/(1+w_de))',n,f'{r:.1e}')
# check 1: anisotropic static potential of a uniformly moving source, W=w/c_s
x,y,z,W=sp.symbols('x y z W',positive=True)
p=1/sp.sqrt(x**2+(1-W**2)*(y**2+z**2))
res=(1-W**2)*sp.diff(p,x,2)+sp.diff(p,y,2)+sp.diff(p,z,2)
print('exact potential residual',sp.simplify(res)); r2=x**2+y**2+z**2
print('O(W^2) minus alpha2 form',sp.simplify(sp.series(p,W,0,4).removeO().coeff(W,2)-(1-x**2/r2)/2/sp.sqrt(r2)))
# check 2: nonlinear static flux y P_X(X0-y^2/2)=F with P=X+s X^2/2, units q=1, X0=1/2
for cs in (.5,.1,.01):
    s=0; e=cs**-2-1           # e=2 X0 P_XX/P_X = s/(1+s/2)
    # P=X+sX^2/2 reaches only e<2; use P_X=exp(e X) (e exact at every X, P_XX>0) as an example
    PX=lambda X:np.exp(e*(X-.5)); J=lambda y:y*PX(.5-y*y/2)
    ym=e**-.5; Fm=J(ym)       # flux maximum: no static solution above it
    F=.1*Fm; ys=brentq(lambda y:J(y)-F,0,ym)
    print(f'c_s={cs}: dlnP_X={np.log(PX(.5-ys**2/2)):.2e}, -N={-e*ys**2/2:.2e}; no static solution above N(linear)={e*Fm**2/2:.2f}')
