"""Independent explicit exact combined tangent-gauge and metric-block test."""
import sympy as S

eta = S.diag(-1,1,1,1)
L = S.Matrix([[1,0],[1,0],[0,1],[0,S.I]])
assert L.T*eta*L == S.zeros(2)
p = S.Matrix([3,2,0,0]); k = S.Matrix([4,1,2,1])
P = S.Matrix.hstack(p,k)
pn = S.Matrix([1,2,0,0,0,0]); kn = S.Matrix([1,3,0,0,0,0])
N = S.Matrix.hstack(pn,kn)
assert (p.T*eta*p)[0]+(pn.T*pn)[0]==0
assert (k.T*eta*k)[0]+(kn.T*kn)[0]==0
E = L*(P.T*eta*L).inv()
assert S.simplify(P.T*eta*E)==S.eye(2)
assert S.simplify(E.T*eta*E)==S.zeros(2)
s,t=S.symbols('s t', real=True)
def sim(A):
    return A.applyfunc(S.simplify)
c=1+s+t; D=S.diag(s,t)
A=c*S.eye(4)-P*D*E.T*eta-E*D*P.T*eta
B=-E*D*N.T
C=c*S.eye(6)
assert sim(A*E-E*S.diag(c-s,c-t))==S.zeros(4,2)
AinvB= -E*S.diag(s/(c-s),t/(c-t))*N.T
assert sim(A*AinvB-B)==S.zeros(4,6)
assert sim(B.T*eta*AinvB)==S.zeros(6)
assert S.simplify(A.det(method='domain-ge')-(c-s)**2*(c-t)**2)==0
ratio=(1+s)*(1+t)/c**2
assert S.diff(S.log(ratio),s,t).subs({s:0,t:0})==2
print("Exact complex null tangent plane, no cross contractions; affine metric normal Schur correction zero.")
print("det(A)/det(eta_t)=(1+s)^2(1+t)^2; sqrt determinant ratio vs pure scale=(1+s)(1+t)/(1+s+t)^2")
print("Mixed derivative of log ratio = 2; not an invariant physical defect (density and coordinate transport needed).")
