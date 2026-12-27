# charged hypers in genus-one fibrations over P2. cubic fibre (Z3): n=3(6K^2-a^2+ab-b^2+K(a+b)), K=3 (formula recalled from the X_F1 model; not re-opened)
r=[]
for a in range(0,10):
  for b in range(0,10):
    c=dict(s1=9-a-b,s2=6-b,s3=3+a-b,s4=2*a-b,s5=6-a,s6=3,s7=a,s8=3+b-a,s9=b,s10=2*b-a)
    if min(c['s1'],c['s4'],c['s10'])>=0: r.append((3*(54-a*a+a*b-b*b+3*(a+b)),a,b))
print('Z3 over P2: min,max charged hypers',min(r),max(r))
# two quadrics in P3 (Z4), degrees (a,2),(3-a,2) in P2xP3: split 2+2 nodes = deg(rank<=2 locus)=10*(a^2+ab+b^2); split 1+3 = c6(Sym2S*(a)+Sym2S*(b)) on G(2,4)xP2
import sympy as sp
x,y,h=sp.symbols('x y h')
for a in (0,1):
    b=3-a
    f=sp.prod([(m+d*h) for d in (a,b) for m in (2*x,x+y,2*y)])
    f=sp.expand(f*(x-y)**2); c=sp.Poly(f,x,y,h).coeff_monomial(h**2*x**3*y**3)
    print('Z4 type',(a,b),'charge2 nodes',10*(a*a+a*b+b*b),'lines in fibres (charge1)',sp.Rational(c,2)*(-1)**1)
