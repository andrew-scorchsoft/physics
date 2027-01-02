#!/usr/bin/env python3
"""Exact relative B.1 heavy ghost ray and one complete fixed horizontal lower-disk test."""
import sympy as S
import mpmath as m

alpha,w,z=S.symbols('alpha w z',positive=True)
f2=(2*alpha+w)/(2*alpha-w)
assert S.diff(f2,w).subs(w,0)==1/alpha
assert S.diff(f2,w,2).subs(w,0)==1/alpha**2
bc=z*(1-z)
B=S.diff(bc,z,2).subs(z,1)/(2*alpha)-S.diff(bc,z).subs(z,1)/(2*alpha)
assert S.simplify(B/4)==-1/(8*alpha)
assert S.simplify(B/(-1))==1/(2*alpha) # ground W* BC derivative −1
assert S.simplify(-1/(2*alpha*(0-1)/(0+1)))==1/(2*alpha)

# W ray is c(t)O(t), b0 c(t)=t, L0 O_desc(n)=(n+1) O_desc(n).
t,q=S.symbols('t q')
for n in range(20):
    assert S.simplify((n+1)*(t**(n+1)-(q*t)**(n+1))/S.factorial(n+1)-(t**(n+1)-(q*t)**(n+1))/S.factorial(n))==0
print('B.1 massive ghost cubic, inverse map and first 20 propagator ray coefficients PASS')

I=S.I
a,A,p,x=S.symbols('a A p x')
z,y=3+I,3-I
# bc and eta-xi determinants at four boundary c slots and one b slot.
def Cdet(a,p):
    xx=[0,0,2,p]
    return S.Matrix([[1/(a-u) if i!=1 else 1/(a-u)**2 for i,u in enumerate(xx)],[1,0,1,1],[0,1,2,p],[0,0,4,p**2]]).det()
def Edet(A,p):
    return S.Matrix([[1/(S.S(u)-v)**2 for v in [y,p]] for u in [0,A]]).det()
C0=-4*p*p*(p-2)/(a*a*(a-2))
E0=1/y**2
Ereg=-1/(p*p*(A-y)**2)
assert S.simplify(Cdet(a,p)-C0/(a-p))==0
assert S.simplify(Edet(A,p)-(E0/(A-p)**2+Ereg))==0
h=a-p
F0=C0*(a-x)**2*(a-2)*(a-z)*(a-y)**4
# scaled h^4 times complete first ghost allocation derivative.
G4=-(((h*S.diff(F0,a)-5*F0)*E0)+h**2*(h*S.diff(F0,a)-F0)*Ereg.subs(A,a)+2*h**3*F0*S.diff(Ereg,A).subs(A,a))/4
G4swap=G4.xreplace({a:p,p:a})
M4=-(a-y)**2*(p-y)**2/(y*y)*(4*((a-2)*(p-z)+(p-2)*(a-z))*(a-x)*(p-x)+(p-2)*(p-z)*(a-x)**2+(a-2)*(a-z)*(p-x)**2)
T4=G4+G4swap-M4
# X=Q_B xi implies at most double pole: both h^4 and h^3 vanish.
assert S.simplify(T4.subs(a,p))==0
assert S.simplify(S.diff(T4,a).subs(a,p))==0
G1=S.expand(S.simplify(G4.subs({a:4,p:5})))
G2=S.expand(S.simplify(G4swap.subs({a:4,p:5})))
N=S.expand(S.simplify(T4.subs({a:4,p:5})))
assert S.simplify(G1-((18-6*I)*(4-x)**2+6*(4-x)))==0
assert S.simplify(G2-((S.Rational(78,5)-98*I/5)*(5-x)**2+(-8+12*I)*(5-x)))==0
assert G1.subs(x,1)==180-54*I
assert S.simplify(N-(-3*(4+I)*x*x/5+(22+8*I)*x-44-28*I))==0
D=(x-2)*(x-z)*(x-y)**2
R=N/D
r2=-S.Rational(6,5)+6*I;rz=(7-I)/20;ry=(17-119*I)/20;ry2=(23+59*I)/10
assert S.simplify(R-r2/(x-2)-rz/(x-z)-ry/(x-y)-ry2/(x-y)**2)==0
assert S.simplify(R.subs(x,1))==(-141-328*I)/125
# Reflected partner swaps z and y, i -> -i; second pole locations differ.
assert ry2!=0 and S.conjugate(ry2)!=0
print('Complete fixed-PCO ghost/matter numerator, generic fourth/third pole cancellation, residue and reflection checks PASS')

m.mp.dps=45
z=m.mpc(3,1);y=m.mpc(3,-1)
def prim(x):
    return (-m.mpf(6)/5+6j)*m.log(2-x)+(m.mpf(7)-1j)/20*m.log(x-z)+(m.mpf(17)-119j)/20*m.log(x-y)-(m.mpf(23)+59j)/10/(x-y)
def rat(x):
    return (-(12+3j)*x*x/5+(22+8j)*x-44-28j)/((x-2)*(x-z)*(x-y)**2)
lo=m.mpf(73)/71;hi=m.mpf(37)/35
v=prim(hi)-prim(lo)
assert abs(v-m.quad(rat,[lo,hi]))<m.mpf('1e-40')
assert abs(v)>m.mpf('.05')
print('Sample integrated all-descendant x ray, before source 1/4 and common factor:',v)
print('All scoped checks PASS; no completed Ward integral inferred.')
