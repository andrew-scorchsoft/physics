import sympy as s
u=s.symbols('u', positive=True); ap=s.symbols('ap', positive=True)
# u=sqrt(z), derivative C=sqrt(z)*dG/dz
D=-ap/(2*u*(u*u-1))
assert s.limit(-u*D,u,0,dir='+')==-ap/2
assert s.limit(-u**3*D,u,s.oo)==ap/2
I=s.eye(2);i=s.I
pa=[s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-i],[i,0]]),s.diag(1,-1)]
S=[I]+[i*x for x in pa];Sb=[I]+[-i*x for x in pa]
p=s.symbols('p:4');e=s.symbols('e:4')
P=sum((p[m]*S[m] for m in range(4)),s.zeros(2));Pb=sum((p[m]*Sb[m] for m in range(4)),s.zeros(2))
assert (P*Pb-sum(x*x for x in p)*I).applyfunc(s.expand)==s.zeros(2)
N0=sum((p[m]*e[n]*Sb[m]*S[n] for m in range(4) for n in range(4)),s.zeros(2))
Ninf=-sum((p[m]*e[n]*Sb[n]*S[m] for m in range(4) for n in range(4)),s.zeros(2))
assert s.expand(s.trace(N0)/2-sum(x*y for x,y in zip(p,e)))==0
assert s.expand(s.trace(Ninf)/2+sum(x*y for x,y in zip(p,e)))==0
assert s.expand(s.trace((N0+Ninf)/2))==0
assert ((N0-Ninf)/2-sum(x*y for x,y in zip(p,e))*I).applyfunc(s.expand)==s.zeros(2)
L,p2=s.symbols('L p2');assert s.limit((s.exp(L*p2)-1)/p2,p2,0)==L
print('Twist endpoint signs, longitudinal inverse-propagator contact, reflected triplet average and stub check pass.')
