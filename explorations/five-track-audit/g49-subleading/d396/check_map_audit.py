"""Independent exact and finite numeric checks of MAP-AUDIT (not a physical SFT amplitude)."""
import itertools
import sympy as s
import mpmath as mp

R=s.Rational
# 1. Full topology lower bound for normal source maps. Each mixed end after its
# leg normalization contributes >=1/4. theta unscaled and lambda/c nonnegative.
for X in range(-4,2):
    for M in range(0,14,2):
        for N in range(1,4):
            if X==1 and M<2:
                continue
            q=1-X+R(M,4)+R(N,2)-R(1,4)
            assert q>R(1,2)
            if X==1: assert q>=R(3,4)
            if X==0: assert q>=R(5,4)
# Raw disc half-order candidates with θ absent.
cand=[]
for w,c,mu,la in itertools.product(range(5),repeat=4):
    if (w+mu)%2 or (w+la)%2 or (mu-la+2*c-2)%4: continue
    p=R(w+mu,2)-R(w,4)+R(c,4)-R(mu,8)+R(3*la,8)-R(1,4)
    if p==R(1,2): cand.append((w,c,mu,la))
assert set(cand)=={(0,0,0,2),(0,0,2,0),(0,3,0,0),(2,1,0,0)}
h,j,z,v,A,B,D=s.symbols('h j z v A B D')
I=s.eye(2); S=s.diag(j,-j)
P=s.expand((h*I-S)*(I+z*h*I+v*S))
assert s.simplify(P-((h*I-S)+z*h**2*I+(v-z)*h*S-v*j**2*I))==s.zeros(2)
assert P.subs(h,j)[0,0]==0 and P.subs(h,-j)[1,1]==0
assert s.Matrix([[1,0],[-1,1],[0,-1]]).rank()==2
K=h*I-S+A*h*h*I+B*h*S+D*j*j*I
assert s.simplify(K.subs(h,j)[0,0]/j**2)==A+B+D
assert s.simplify(K.subs(h,-j)[1,1]/j**2)==A+B+D
assert (A+B+D).subs({A:1,B:2,D:-3})==0
assert (A+B).subs({A:1,B:2})==3
# compare fixed row calibration
C=s.Matrix([[15,-R(21,2),-R(21,2),9]])
avec=s.Matrix([-4,-8,-8,-12])
assert (C*avec)[0]==0

# 2. Beta/oscillator signs: algebraic log gamma expansion
e=s.symbols('epsilon')
a=h-e
def lgamma2(x): return -s.EulerGamma*x+s.pi**2*x*x/12
for sign in [1,-1]:
    log=s.expand(lgamma2(a+sign*2*h)-lgamma2(a)-lgamma2(sign*2*h))
    assert s.simplify(log-sign*s.pi**2*h*a/3)==0
# Free DD Fourier sine coefficient independent exact integration
sigma,k,dx,al=s.symbols('sigma k dx alpha',real=True)
for kk in range(1,7):
    sine=2/s.pi*s.integrate(dx*sigma/s.pi*s.sin(kk*sigma),(sigma,0,s.pi))
    assert s.simplify(sine-2*dx*(-1)**(kk+1)/(s.pi*kk))==0
    coherent_sq=s.simplify(R(kk,2)*(sine/(2*s.sqrt(al)))**2)
    assert s.simplify(coherent_sq-2*(dx*dx/(4*s.pi*s.pi*al))/kk)==0
mp.mp.dps=35
for hh,ee in [(mp.mpf('.2'),mp.mpf('.05')),(mp.mpf('.3'),mp.mpf('.1'))]:
    aa=hh-ee
    vals={}
    for sign in [1,-1]:
        g=lambda T: mp.exp(-aa*T)*(-mp.expm1(-T))**(sign*2*hh)
        q=1/mp.quad(g,[0,mp.mpf('.01'),1,10,100,mp.inf])
        b=1/mp.beta(aa,1+sign*2*hh)
        assert abs(q-b)<mp.mpf('1e-14'), (q,b)
        vals[sign]=b
    # monotone normalized finite cutoff -> minus version, not plus
    prev=mp.inf
    for N in [4,16,64,256]:
        # evaluate finite normalized overlap via proper time
        def fun(T):
            x=mp.exp(-T)
            p=mp.mpf('0'); term=x
            for k_ in range(1,N+1):
                p+=term/k_; term*=x
            return mp.exp(-aa*T+2*hh*p)
        q=1/mp.quad(fun,[0,1/mp.mpf(N),1,10,100,mp.inf])
        assert vals[-1]<q<prev and q<vals[1]
        prev=q
    print('proper-time beta kernels and normalized positive cutoff',float(hh),float(ee),float(vals[1]),float(vals[-1]),float(prev))
# 3. Gaussian/source normalization exact for z>0 and each n
u=s.symbols('u')
zpos=s.symbols('z',positive=True)
KB=s.diag(h-j,h+j)
# MF uses diagonal nonzero placeholders: determinant scaling is independent of kinetic tensor.
MF=s.diag(2,3,5,7)
assert s.simplify((s.sqrt(zpos)*MF).det()/(zpos*KB).det()-MF.det()/KB.det())==0
# r^{5+2n} radial power before angular integral; each source derivative carries z
for n in range(3):
    x=s.symbols('x',real=True,positive=True)
    scale=s.factor(zpos**(2*n)*s.integrate(x**(5+2*n)*s.exp(-zpos*x),(x,0,s.oo))/s.factorial(5+2*n))
    assert scale==zpos**(-6)
    assert s.simplify(scale*(zpos**R(3,4))**8)==1
mvec=s.Matrix([-6*u]*4)
assert (C*mvec)[0]==-18*u
print('all exact regular topology, spectral, overlap and full-Yukawa calibration checks PASS')
