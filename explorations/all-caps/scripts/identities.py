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
Bv = dy/w; dav = qda/q
def DV(ff): return (diff(ff, v)*F[0]+diff(ff, y)*F[1]+diff(ff, z)*F[2]+diff(ff, dv)*dF[0]+diff(ff, dy)*dF[1])
print('sec 3  (da, dy/w) solves (6):', S(q*DV(dav)-((P/n-2*a)*dav+w*(4-P/(n*q))*Bv)), S(q*DV(Bv)-(-(a+n)/n*dav+a*w/(n*q)*Bv)))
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
# equations (16) for Omega and c, treating d_a Z and d_a m as unknowns
A0, Q0, Zz, Zza, mm, mma = symbols('A0 Q0 Zz Zza mm mma'); n0 = A0-Q0; vv = (1-Q0**2)/2; yy = A0*Q0-(1+Q0**2)/2
P0 = A0**2-1-2*n0**2; d0 = Zz-vv; ww = yy+Zz; z1 = 2*Zz-k0*ww*n0/Q0; N0 = P0+d0; RR = Rf.subs({aa: A0, nn: n0, m_: mm})
dZ = (Q0*z1-P0*Zza)/d0; dm = (RR-P0*mma)/d0
dA = lambda ff: diff(ff, A0)+diff(ff, Zz)*Zza+diff(ff, mm)*mma
Zat = dA(Q0*z1)-diff(P0, A0)*Zza-dA(d0)*dZ; mat = dA(RR)-diff(P0, A0)*mma-dA(d0)*dm
tau = lambda ff: P0*diff(ff, A0)-d0*diff(ff, Q0)+diff(ff, Zz)*Q0*z1+diff(ff, Zza)*Zat+diff(ff, mm)*RR+diff(ff, mma)*mat
O0 = -n0*Zza/d0; c0 = n0*mma/RR; h0 = 1-c0*P0/n0
rn = (nn*diff(Rf, nn)/Rf).subs({aa: A0, nn: n0, m_: mm}); ra = (nn*diff(Rf, aa)/Rf).subs({aa: A0, nn: n0, m_: mm})
print('sec 6  Omega_tau:', S(tau(O0)-(k0*n0*(n0*Q0+ww)/d0+O0*(3*Q0-k0*n0-2*A0+4*n0+N0/n0-2*Q0*z1/d0)-P0/n0*O0**2)),
      ' c_tau:', S(tau(c0)-(h0*(rn+ra+O0)-c0*(2*A0-4*n0-N0/n0+d0/n0*rn))))
# the centre (remark in section 5). Linear star with eps_c = 1, rh = 4 pi r^2, th = p_c/eps_c, softness k0 = 1/s
rh, th, s_, T1, X1, kb, kp, Bs = symbols('rho theta s T1 X1 kb kp b'); k_ = 1/s_
d1 = (1+th)*(1+3*th)/6                       # p = th - d1 rho + ..., eps = 1 - k0 d1 rho + ...
cen = {v: rh/3-k_*d1*rh**2/5, y: th*rh-d1*rh**2, z: rh-k_*d1*rh**2, k: k_, k0: k_}
lead = lambda ff, j: S(series(ff, rh, 0, j+1).removeO())
print('sec 5  centre, structure:', [lead(2*rh*diff(cen[U_], rh)-F_.subs(cen), 2) for U_, F_ in ((v, z-v), (y, 2*y-w*g), (z, 2*z-k0*w*g))])
Jc = Matrix([cen[v], cen[y]]).jacobian([th, rh]).inv()
dvy = lambda ff: Matrix([[diff(ff, th), diff(ff, rh)]])*Jc         # (d/dv at fixed y, d/dy at fixed v)
Kc = 1+2*T1*rh                               # tan t_L, with t_L = pi/4 + T1 rho + ...
rR = (1+2*y)*Ks**2+(1-2*n**2)*Ks+2             # a R1/n^2; the factors of q combine, so everything below is rational
T1v = solve(limit(cancel((((1-2*v)/(1+y-v)*rR-2*Ks*N*(1-2*v)/(v+y)).subs(cen).subs(Ks, Kc)-2*rh*diff(Kc, rh))/rh), rh, 0), T1)[0]
Kc = Kc.subs(T1, T1v); mL = cancel((n**2).subs(cen)*Kc)
dvm, dym = dvy(mL)                           # d_n at fixed a is q d_v - n d_y, since dq = -dn and a stays fixed
quot = cancel((1+y-v).subs(cen)*dvm-((v+y)*(1+y-v)/(1-2*v)).subs(cen)*dym)*cancel(((z-v)/(n**2*rR)).subs(cen).subs(Ks, Kc))
print('sec 5  centre, d_n m_L (z-v)/R1 - 1/(1+3 theta):', S(limit(cancel(quot), rh, 0)-1/(1+3*th)))
# b = w psi/zeta when the perturbation has its own softness kp, on a background of softness kb
bp = lambda B_: -w*Gam+B_*(5-2*g-w*E)-kp*B_**2/w
Xs = Bs/w; dw = 2*w-w*g-kb*w*g
print('sec 5  b equation (no kb in it):', S(Bs/w*dw+w*(-Gam+Xs*(3-g-w*E)+kb*g*Xs-kp*Xs**2)-bp(Bs)))
XL = 3*s_+X1*rh; eqX = ((-Gam+Xs*(3-g-w*E)+k0*g*Xs-k0*Xs**2).subs(Bs, w*Symbol('XX'))).subs(cen).subs(Symbol('XX'), XL)
XL = XL.subs(X1, solve(lead(eqX, 1).coeff(rh, 1)-2*X1, X1)[0]); bL = w.subs(cen)*XL; bv, by = dvy(bL)
src = diff(bp(Bs), z).subs(kp, k0).subs(cen).subs(Bs, bL)-(bv-g.subs(cen)*by)
print('sec 5  centre, S_b + (2/15)(1+15s-9(1-s)theta) rho:', S(rh*limit(cancel(src/rh), rh, 0)+Rational(2, 15)*(1+15*s_-9*(1-s_)*th)*rh))
