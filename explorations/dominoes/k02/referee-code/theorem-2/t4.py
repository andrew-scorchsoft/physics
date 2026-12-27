# su(N)^2, 3 pairs: generic charges and locus of zeros: AF / other quivers of the source class: scan for zeros inside the disc
import sympy as sp
a,b,Y=sp.symbols('a b Y')
print(sp.factor((1-a**2*b**2-a+a*b**2)**2-b**2*(1-a**2)**2))
# regular two-node, r=2/3: n adjoints per node, m pairs, n+m=3
for n in range(4):
  m=3-n;print(n,m,sp.factor((1-n*Y/(1+Y+Y**2))**2-(m*Y/(1+Y+Y**2))**2))
