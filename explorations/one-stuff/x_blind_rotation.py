"""D263 blind solver: rotation coefficient, screened Newton constant, Brans-Dicke test.
1. tphi sector of f R + sum A_i L_i on the slow-rotation metric (static, phi=q t+p(r)).
2. Weak-field spherical equations from L_e4 solved for the Vainshtein branch; compare
   with gamma_0..gamma_3 of Dima & Vernizzi 1712.04731 (c_T=1).
3. Massless Brans-Dicke: ratio against the PPN factor (1+gamma)/2."""
import sympy as sp
t,r,th,ph,q,w0=sp.symbols('t r theta phi q epsilon')
N,B,p,w=[sp.Function(n)(r) for n in ('N','B','p','w')]
f,A1,A3,A4,A5=sp.symbols('f A1 A3 A4 A5')
x=[t,r,th,ph]; s=sp.sin(th)
g=sp.zeros(4); e=w0
g[0,0]=-N**2+e**2*r**2*s**2*w**2; g[1,1]=B**2; g[2,2]=r**2; g[3,3]=r**2*s**2
g[0,3]=g[3,0]=-e*r**2*s**2*w
gi=sp.simplify(g.inv())
G=[[[sum(gi[a,d]*(sp.diff(g[d,b],x[c])+sp.diff(g[d,c],x[b])-sp.diff(g[b,c],x[d])) for d in range(4))/2
     for c in range(4)] for b in range(4)] for a in range(4)]
G=[[[sp.simplify(z) for z in y] for y in X] for X in G]
def Ric(b,c): return sum(sp.diff(G[a][b][c],x[a])-sp.diff(G[a][b][a],x[c])
      +sum(G[a][a][d]*G[d][b][c]-G[a][c][d]*G[d][b][a] for d in range(4)) for a in range(4))
R=sp.expand(sum(gi[a,b]*Ric(a,b) for a in range(4) for b in range(4)))
P=sp.Function('P')(r)                     # P = d phi/dr
dphi=[q,P,0,0]
H=sp.Matrix(4,4,lambda a,b: sp.diff(dphi[a],x[b])-sum(G[c][a][b]*dphi[c] for c in range(4)))
up=gi*sp.Matrix(dphi); Hm=gi*H
L1=(Hm*Hm).trace(); L2=Hm.trace()**2; Y=(up.T*H*up)[0]
L3=Hm.trace()*Y; V=H*up; L4=(V.T*gi*V)[0]; L5=Y**2
c2=lambda z: sp.simplify(sp.expand(sp.series(sp.simplify(z),e,0,3).removeO()).coeff(e,2))
X=(q**2/N**2-P**2/B**2)/2
k=(r**2*s**2*sp.diff(w,r)**2)/(2*N**2*B**2)
print('R at eps^2, w\'^2 part / k   :',sp.simplify(c2(R).coeff(sp.diff(w,r),2)*sp.diff(w,r)**2/k), '(R also has w w\'\' terms? ',sp.simplify(c2(R)-k),')')
print('L1 / (2 X k)                 :',sp.simplify(c2(L1)/(2*X*k)))
print('L2,L3,L4,L5 at eps^2         :',[c2(z) for z in (L2,L3,L4,L5)])
print(' => L_rot = (f+2 X A1) k : the coefficient is M^2/2 at the local X; no other function enters.\n')

# 2. spherical weak field, c_T=1. x-type first integrals
aH,b1,f0=sp.symbols('alpha_H beta_1 f',nonzero=True)
b3=-4*b1*(1+aH)-2*b1**2
m=sp.Function('m')(r); g0,c1,c2_=sp.symbols('g0 c1 c2')
# unknown chi'=u, psi'=S ; psi'^2=:Z ; Phi'=u-Z'/2 ; Psi'=Phi'+aH u.  G units: rho/f0 -> m'/(r^2) *4 , m=G_* M
GN,k1,k2=sp.symbols('GN k1 k2')           # u=k1 m'/r+k2 m'' ; Phi'=GN m/r^2+k3 m''
k3=sp.symbols('k3')
u=k1*m.diff(r)/r+k2*m.diff(r,2)
Phip=GN*m/r**2+k3*m.diff(r,2)
Zp=2*(u-Phip)                             # Z' ; Z solved below
z1,z2=sp.symbols('z1 z2'); Z=z1*m/r+z2*m.diff(r)
eqs=[sp.expand(Z.diff(r)-Zp)]
Psip=Phip+aH*u
# E_Phi flux (div F = rho/f0, F_r = 4 m G*/r^2 -> 4 m/r^2):
# E3 flux = 2Z/r ; div(lap psi grad psi) flux = lap psi*psi' = Z'/2+2Z/r
F=4*(1+aH)*Psip-2*aH*2*Z/r-4*b1*(Z.diff(r)/2+2*Z/r)-2*b3*u
eqs.append(sp.expand(F-4*m/r**2))
# E_psi flux / psi' = 0
Pdiv=lambda fl: sp.expand((r**2*fl).diff(r)/r**2)
Pq=Pdiv(4*aH*Psip-4*aH*Z/r-4*b1*(Z.diff(r)/2+2*Z/r)-2*b3*u)
# cofactor flux of (lap chi lap psi - chi_ij psi_ij) = 2 u psi'/r
# d/dr(psi' u) - lap psi u = psi' u' - 2 psi' u/r
E=Pq+4*aH*2*u/r-4*b1*(u.diff(r)-2*u/r)
eqs.append(sp.expand(E))
D=[m.diff(r,n) for n in range(4,0,-1)]+[m]
lin=[]
for eq in eqs:
    eq=sp.expand(eq)
    for d in D:
        c=eq.coeff(d); eq=sp.expand(eq-c*d)
        lin+= [sp.expand(c*r**6).coeff(r,n) for n in range(0,9)]
sol=sp.solve([l for l in lin if l!=0],[GN,k1,k2,k3,z1,z2],dict=True)
for S_ in sol:
    print({str(a):sp.factor(b) for a,b in S_.items()})
    print('1/GN (= M^2 8 pi G_N inverse) =',sp.expand(sp.simplify(1/S_[GN])),' expected 1-alpha_H-3 beta_1')
    print('gamma1 check',sp.simplify(S_[k3]/S_[GN]+(aH+b1)**2/(2*(aH+2*b1))),'(in units G_N; 0 if ratio is to G_N)',
          sp.factor(S_[k3]))
w_=sp.symbols('omega'); GNbd=(2*w_+4)/(2*w_+3); gam=(1+w_)/(2+w_)
print('\nBrans-Dicke: mu=G_rot/G_N =',sp.simplify(1/GNbd),'; PPN (1+gamma)/2 =',sp.simplify((1+gam)/2))
