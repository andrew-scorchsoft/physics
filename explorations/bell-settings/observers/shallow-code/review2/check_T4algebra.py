"""T4 / Lemma N algebra: r=(v'-1/2)/(v'+1/2), v'=v/j.
(i) (1-r)/(1-|r|) = max(1, 1/(2v'));  (ii) thermal Wigner variance (j/2)(1+|r|)/(1-|r|)
equals j^2/(4 s^2) when s^2<j/2 and s^2 otherwise (v=s^2);  (iii) the identity
(jhat+1/2-u.J)(jhat+1/2+u.J) = J1^2+J2^2+1/4 on a spin-j matrix representation."""
import sympy as sp, numpy as np
vp, j, s = sp.symbols('vp j s', positive=True)
r = (vp - sp.Rational(1,2))/(vp + sp.Rational(1,2))
lo = sp.simplify(((1-r)/(1+r)).subs(vp, sp.Rational(1,5)))  # r<0 branch at v'=1/5
print("(i) v'=1/5:", lo, "expected", 1/(2*sp.Rational(1,5)))
print("(i) v'=2:", sp.simplify(((1-r)/(1-r)).subs(vp,2)))
var_neg = sp.simplify((j/2)*(1-r)/(1+r))      # |r|=-r
var_pos = sp.simplify((j/2)*(1+r)/(1-r))
print("(ii) s^2<j/2:", sp.simplify(var_neg.subs(vp, s**2/j) - j**2/(4*s**2)))
print("(ii) s^2>j/2:", sp.simplify(var_pos.subs(vp, s**2/j) - s**2))
for jj in [0.5, 3, 7.5]:
    d = int(2*jj+1); m = jj-np.arange(d); Jp = np.zeros((d,d))
    for k in range(1,d): Jp[k-1,k] = np.sqrt((jj-m[k])*(jj+m[k]+1))
    J1=(Jp+Jp.T)/2; J2=(Jp-Jp.T)/2j; Ju=np.diag(m); I=np.eye(d)
    lhs=((jj+.5)*I-Ju)@((jj+.5)*I+Ju); rhs=J1@J1+J2@J2+.25*I
    print(f"(iii) j={jj}: error {np.abs(lhs-rhs).max():.1e}")
