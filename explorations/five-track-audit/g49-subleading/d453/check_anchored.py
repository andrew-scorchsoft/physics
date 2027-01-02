from math import log
import sympy as S
from fractions import Fraction
x=S.symbols("x",real=True); alpha=S.symbols("alpha",positive=True)
B,r=S.symbols("B r",real=True)
pi=S.pi
m_o=1/(2*pi*alpha)
for n in range(5):
    w=S.Rational(2*n+1,2)
    f=S.sqrt(2/pi)*S.sin(w*x)
    d=B*r/pi*S.integrate(x*f,(x,0,pi))
    assert S.simplify(d-B*r/pi*S.sqrt(2/pi)*(-1)**n/w**2)==0
    j=S.simplify(d*S.sqrt(m_o*w/2))
    vertex=B/(2*pi*alpha)*(-r/pi)*f.subs(x,pi)/S.sqrt(2*m_o*w)
    assert S.simplify(vertex+w*j)==0
    assert S.simplify(j-B*r*(-1)**n/(S.sqrt(2)*pi**2*S.sqrt(alpha)*w**S.Rational(3,2)))==0
    for m in range(1,6):
        g=S.sqrt(2/pi)*S.sin(m*x)
        I=S.integrate(f*g,(x,0,pi))
        assert S.simplify((w*w-m*m)*I-f.subs(x,pi)*S.diff(g,x).subs(x,pi))==0
        jpair=B*I*(m-w)/(2*S.sqrt(m*w))
        vpair=B/(2*pi*alpha)*f.subs(x,pi)*S.diff(g,x).subs(x,pi)/(2*m_o*S.sqrt(w*m))
        assert S.simplify(vpair+(w+m)*jpair)==0
        assert S.simplify(jpair+B*(-1)**(n+m)*m/(pi*(w+m)*S.sqrt(w*m)))==0
# Fermion first-order Green identity on both mode lattices
for r0 in range(-2,3):
    for s0 in range(-2,3):
        for rr,ss in [(S.Integer(r0),S.Rational(2*s0+1,2)),(S.Rational(2*r0+1,2),S.Integer(s0))]:
            f=S.exp(S.I*(ss-rr)*x)/(2*pi)
            I=S.integrate(f,(x,-pi,pi))
            assert S.simplify((ss-rr)*I+S.I*(f.subs(x,pi)-f.subs(x,-pi)))==0
# Finite retained projector endpoint on actual nonzero level gap.
h=S.symbols("h",positive=True); T=S.symbols("T",positive=True)
gap=S.Rational(3,2); E=h+gap; j=S.symbols("j",real=True)
F=lambda L:(1-S.exp(-T*L))/L
J=S.Matrix([[0,-j],[j,0]]); K=S.diag(0,1); ff=S.diag(F(h),F(E))
comm=lambda A,B:A*B-B*A
true=comm(J,K*ff)[1,0]; frozen=(K*comm(J,ff))[1,0]
assert S.simplify(true+j*F(E))==0
assert S.simplify(true-frozen+j*F(h))==0
assert S.limit(true-frozen,h,0)==-T*j
G=S.Matrix([[2,3],[3,5]])
assert comm(J,G*G)==G*comm(J,G)+comm(J,G)*G
# Anchored phase/contact, all 24 mixed generators; distribution S_a delta(S)=0.
p=S.symbols("p0:4",real=True); z=S.symbols("z0:6",real=True)
k=S.symbols("k0:4",real=True); a=S.symbols("a0:4",real=True)
rvec=S.symbols("r0:6",real=True)
oldphase=S.exp(S.I*sum((p[t]+k[t])*a[t] for t in range(4)))
# Generic test polynomial with mixed momentum dependence.
H=1+sum((i+2)*z[i]**2 for i in range(6))+sum((j+3)*p[j]**2 for j in range(4))+sum((i+j+1)*z[i]*p[j] for i in range(6) for j in range(4))
for i in range(6):
  for j0 in range(4):
    D=lambda f:z[i]*S.diff(f,p[j0])-p[j0]*S.diff(f,z[i])
    delta=S.I*((p[j0]+k[j0])*rvec[i]-z[i]*a[j0])*oldphase*H+D(oldphase*H)
    expected=oldphase*(S.I*(p[j0]+k[j0])*rvec[i]*H+D(H))
    assert S.expand((delta-expected)/oldphase)==0
    assert ((p[j0]+k[j0])*rvec[i]).subs(k[j0],-p[j0])==0
# Exact orthogonal anchored geometry in a mixed plane.
th=S.symbols("th",real=True)
R=S.Matrix([[S.cos(th),-S.sin(th)],[S.sin(th),S.cos(th)]])
N=R*S.Matrix([0,1]); xi=S.Matrix([a[0],r])
Y=S.Matrix([a[0],0]); Ynew=xi+R*(Y-xi)
assert S.trigsimp((N.T*(xi-Ynew))[0]-r)==0
# SWY A.33 and A.35 -> canonical LSZ conversion in physical coupling.
g=S.symbols("g_B",positive=True)
gs=16*pi**S.Rational(5,2)*alpha**2*g
go2=S.simplify(4*S.sqrt(pi)*gs/(2*pi*S.sqrt(alpha))**2)
assert go2==16*pi*alpha*g
assert S.simplify((pi*S.sqrt(alpha/2))**2*go2-(2*pi)**3*alpha**2*g)==0
# Pair generator rectangular cutoff: numerical sanity, analytic proof in note.
for Ncut in (16,64,256,1024):
  v=sum(m/((n+0.5)*(n+0.5+m)**2) for n in range(Ncut) for m in range(1,Ncut+1))
  assert abs(v-log(Ncut)**2/2)<4*log(Ncut)+4
print("D453 anchored rotation, ND/DD scalar and fermion overlap, projected endpoint, phases, physical coupling and UV sanity: PASS")
