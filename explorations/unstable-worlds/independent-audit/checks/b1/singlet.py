"""Check of the linearised code in the trivial representation against an independent nonlinear 5D reduction
(a1,a2,a3,chi) with A_3=chi*psi~; also shows effect of freezing chi (paper's three-scalar potential)."""
import numpy as np, sympy as sp, scipy.linalg as sl, kk
kk_ad=kk.ad.copy()
def trivial():
    kk.ad_rep=np.zeros((8,1,1))
trivial()
# patched versions using trivial rep
src=open('kk.py').read().replace("ad[:6],t)","np.zeros((6,1,1)),t)").replace("(8,)","(1,)").replace("range(8):\n            v=np.zeros(8)","range(1):\n            v=np.zeros(1)").replace("np.einsum('kj,...j->...k',ad[al],w)","0*w").replace("6,8)","6,1)").replace("6,8]","6,1]").replace("eta[6,7]=eta[7,6]=-.5","eta=np.eye(1)").replace("return A\nS0","return A\nS0").replace("(6,6,6,8)","(6,6,6,1)").replace("(6,6,8)","(6,6,1)")
ns={'__name__':'triv'};exec(compile(src,'triv','exec'),ns)
u=sp.symbols('u1:4');ch=sp.symbols('chi');g=sp.symbols('g1:4');A0=sp.symbols('A1:4')
a=[A*sp.exp(x) for A,x in zip(A0,u)];e3=a[0]*a[1]*a[2]
R6=2*sum((a[i]**2-a[j]**2-a[k]**2+6*a[j]*a[k])/e3 for i,j,k in ((0,1,2),(1,2,0),(2,0,1)))
G2=sum((g[i]+4*ch)**2/(a[(i+1)%3]*a[(i+2)%3])**2 for i in range(3))
U=e3**sp.Rational(-2,3)*(-R6+G2/2); X=list(u)+[ch]
at0={x:0 for x in X}
grad=sp.lambdify((A0,g),[sp.diff(U,x).subs(at0) for x in X]);hess=sp.lambdify((A0,g),sp.hessian(U,X).subs(at0))
np.set_printoptions(precision=8,suppress=True)
for m in (68,50,3.,5.2,6.5):
    a_=kk.roots(m);b=kk.fluxes(a_);x=b/a_;gam=np.array([x[i]*a_[(i+1)%3]*a_[(i+2)%3] for i in range(3)])
    gr=np.array(grad(a_,gam),float);H=np.array(hess(a_,gam),float);v=a_.prod();L2=24/(x@x)
    J=np.ones((3,3));K=np.zeros((4,4));K[:3,:3]=.25*(2*np.eye(3)+4*J/3);K[3,3]=.5*4/v
    w=sl.eigh(H,2*K)[0]*v**(2/3)*L2
    He=H[:3,:3]-np.outer(H[:3,3],H[3,:3])/H[3,3]
    w3=sl.eigh(He,2*K[:3,:3])[0]*v**(2/3)*L2
    s=ns['spectrum'](a_,b)
    print(m,'grad',np.abs(gr).max().round(9),'\n  nonlinear 4 scalars',w,'\n  KK code singlets   ',s[0],'\n  chi integrated out ',w3)
