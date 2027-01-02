"""Literal source differentiation and formal null contact test; no physical counterterm assumed."""
import sympy as S
M,s,t,f,g,e,h,L,Sigma,Sigmabar,R,b = S.symbols("M s t f g e h L Sigma Sigmabar R b", real=True)
phi=e*f+h*g
m=M+S.I*s*phi
mbar=M-S.I*t*phi
action=m*Sigma/2+mbar*Sigmabar/2-2*m*mbar*L
at0={e:0,h:0}
assert S.simplify(S.diff(action,e).subs(at0)-f*(S.I*s*Sigma/2-S.I*t*Sigmabar/2-2*S.I*(s-t)*M*L))==0
assert S.simplify(S.diff(action,e,h)+4*s*t*f*g*L)==0
sf=8*S.pi*R**2*b*M**2
assert S.diff(sf,e,h)==0
assert S.diff(sf,M,e)==0
assert S.diff(sf,M,2)==16*S.pi*R**2*b
print("D428: literal cross Hessian and fixed-pole source null test passed.")
