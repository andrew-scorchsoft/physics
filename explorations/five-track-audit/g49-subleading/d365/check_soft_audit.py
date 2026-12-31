#!/usr/bin/env python3
"""Independent algebraic check of generic soft sews (no hard-amplitude calculation)."""
import sympy as s
I=s.I; b,y=s.symbols('b y', real=True)
K2=s.symbols('K2', nonzero=True); fu,fb,fbb=s.symbols('f_tau f_bar f_barbar')
# cubic coefficient from labeled all-incoming momentum contractions
q12=K2/2; q13=q23=-K2/2
c=-I*b/(2*s.sqrt(2))
Vttt=s.expand(-2*c*(q12+q13+q23))
Vttb=s.expand(-2*c*(q13+q23-q12))
assert Vttt==c*K2 and Vttb==3*c*K2
old=2*b*b*y*y*fbb+I*b*b*y*(fb-fu)/2
sew=(-Vttt*s.sqrt(2)*b*y*fu-Vttb*s.sqrt(2)*b*y*fb)/K2
assert s.simplify(old+sew-(2*b*b*y*y*fbb+2*I*b*b*y*fb))==0
q=s.symbols('q')
assert old.subs({fbb:0,fb:0,fu:2*s.pi*I*q})==s.pi*b*b*y*q
assert s.simplify(sew.subs({fb:0,fu:2*s.pi*I*q})+s.pi*b*b*y*q)==0
# Maxwell leading scalar contractions after transversality identities:
U,V=s.symbols("k_dot_u k_dot_v", nonzero=True)
T=s.symbols('T')
for sigma in (-1,1):
 r=I*b*(sigma-1)/(2*s.sqrt(2))
 # contraction divided by V_hard(k).e and by generic epsilon
 F=-r*(2*U+V)
 starF=-sigma*I*r*V
 ordered=-b/s.sqrt(2)*(starF-I*F)/(2*(U+V))
 direct=b*b*(1-sigma)/2
 assert s.simplify(ordered-r*r)==0
 assert s.simplify(2*ordered+direct)==0
Z=1+I*b*T/s.sqrt(2)-b*b*T*T/2
r=-I*b/s.sqrt(2)
assert s.series(Z**2*(1+r*T)**2,T,0,3).removeO().expand()==1
print("Independent cubic scalar and generic Maxwell soft algebra: PASS")
