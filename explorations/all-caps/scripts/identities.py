"""Computer algebra checks of every displayed identity in PROOF.md. Each line should print 0 or True."""
from sympy import *
v, y, z, k, k0, x = symbols('v y z k k0 x', positive=True)
E = 1/(1-2*v); w = y+z; g = (v+y)*E; q = sqrt(1-2*v); a = (1+y-v)/q; n = (v+y)/q
P = 2*y-n**2; N = P+z-v; b = a**2-1
Gam = g**2+(4*v+2*y)*E
def D(f, kk=k):                 # d/dx along a star of softness kk; Z = zeta, Ps = psi, nu_x = g, r_x = r
    return (diff(f, v)*(z-v)+diff(f, y)*(2*y-w*g)+diff(f, z)*(2*z-kk*w*g)
            + diff(f, Z)*Ps*kk+diff(f, Ps)*psd(kk)+diff(f, r)*r+diff(f, nu)*g)
r, nu, Z, Ps = symbols('r nu zeta psi')
wt = w*exp(3*nu)/(r**5*q)       # b_wt up to 4 pi: (eps+p) e^{lambda+3nu}/r^3
def psd(kk):                    # (wt psi)' = -wt Gam zeta
    dl = (diff(wt, v)*(z-v)+diff(wt, y)*(2*y-w*g)+diff(wt, z)*(2*z-kk*w*g)+diff(wt, r)*r+diff(wt, nu)*g)/wt
    return -Gam*Z-dl*Ps
S = simplify
print('sec 1  a,n:', S(q-(a-n)), S(y-(a**2-n**2-1)/2), S(q*D(a)-P), S(q*D(n)-N))
X = Ps/Z
print('sec 2  G08 mode equation:', S(D(X)-(-Gam+X*(3-g-w*E)+k*X*(g-X))))
f = exp(nu)/r**3
A = w*f/q*Ps; B = f*(Ps-g*Z)
print('sec 2  A_tau, B_tau:', S(q*D(A)-((P/n-2*a)*A+w*(4-P/(n*q))*B)), S(q*D(B)-(-(a+n)/n*A+a*w/(n*q)*B)))
print('sec 2  4nq-P:', S(4*n*q-P-(4*v+2*y+n**2)), ' q A - w B = w f g zeta:', S(q*A-w*B-w*f*g*Z))
K = ((b-2*a*n)*B+a*A)/(n*q*B); K0 = (b-2*a*n)/(n*q)
Rk = lambda KK: ((1+2*y)*KK**2+(1-2*n**2)*KK+2)/a
print('sec 2  Riccati:', S(q*D(K)-(Rk(K)-2*K*N/n)))
Ks = symbols('K'); print('sec 2  K0 at y=0:', S((K0+(2*q+n)/q).subs(y, 0)))
# m form
print('sec 2  m_tau:', S(q*D(n**2*K)-n**2*Rk(K)))
# family of linear stars: variations
dv, dy, e = symbols('dv dy e')
F = Matrix([z-v, 2*y-w*g, 2*z-k0*w*g]); U = Matrix([v, y, z]); dU = Matrix([dv, dy, k0*dy]); JF = F.jacobian(U); dF = JF*dU; FF = JF*F
W = F[0]*dy-F[1]*dv; M = F[0]*k0*dy-F[2]*dv
Wd = FF[0]*dy+F[0]*dF[1]-FF[1]*dv-F[1]*dF[0]; Md = FF[0]*k0*dy+F[0]*dF[2]-FF[2]*dv-F[2]*dF[0]
qda = dy+g*dv; tr = diff(F[1], y)-1-k0*g
print('sec 3  W:', S(Wd-tr*W-2*(z-k0*y)*qda), ' M:', S(Md-(diff(F[2], z)-1)*M+k0*(g+w*E)*W))
da = diff(a, v)*dv+diff(a, y)*dy; print('sec 3  q da = dy + g dv:', S(q*da-qda))
print('sec 3  Buchdahl: (n^2 + n_tau - 2 q n) - (z - 3v):', S(n**2+N-2*q*n-(z-3*v)))
# criterion
aa, nn, KK, ZZ, c, om = symbols('a n K Zv c omega')   # ZZ = z - v
R = lambda A_, N_, m_: ((A_**2-N_**2)*m_**2/N_**2+(1-2*N_**2)*m_+2*N_**2)/A_
m_ = symbols('m'); Rf = R(aa, nn, m_); sb = {m_: KK*nn**2}
Rn = diff(Rf, nn).subs(sb); Ra = diff(Rf, aa).subs(sb); R0 = Rf.subs(sb); Rd = Ra+Rn
print('sec 5  R_n, R_a:', S(Rn-nn/aa*(4-4*nn**2*KK-2*aa**2*KK**2)), S(Ra-nn**2/aa**2*((aa**2+nn**2)*KK**2-(1-2*nn**2)*KK-2)))
Pp = aa**2-1-2*nn**2; Nn = Pp+ZZ; Pd = 2*aa-4*nn
cd = (1-c*Pp/nn)*(nn*Rd/R0+nn*om)-c*(Pd-Nn/nn+ZZ*Rn/R0)
h = 1-c*Pp/nn; Ptau = 2*aa*Pp-4*nn*Nn
hd = -cd*Pp/nn-c*(Ptau/nn-Pp*Nn/nn**2)
bb = aa**2-1; T = 2*bb+2*nn**2*(1-bb)*KK-KK**2*(aa**2*bb-4*aa**2*nn**2+2*nn**4)
print('sec 5  h_tau:', S(hd-(-h*Pp*(Rd/R0+om)+(1-h)*ZZ*2*nn*T/(aa*Pp*R0))))
# fixed point of p = s eps
s = symbols('s', positive=True); g1 = (v+s*z)/(1-2*v); FP = Matrix([z-v, 2*z-(1+s)/s*z*g1]); v0 = 2*s/(s**2+6*s+1)
print('sec 3  fixed point:', S(FP.subs(z, v).subs(v, v0)).T, factor(S((lambda J: J.trace()**2-4*J.det())(FP.jacobian([v, z]).subs(z, v).subs(v, v0)))))
# s = 0 : isothermal
V, u = symbols('V u'); Kn = (2*u-4+V)/(2-V)
print('sec 7  s=0 mode:', S(diff(Kn, V)*V*(u-1)+diff(Kn, u)*u*(3-V-u)-(Kn**2+Kn+2-2*Kn*(u-1))))
