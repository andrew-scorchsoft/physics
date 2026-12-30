import sympy as sp
k=sp.Symbol('k',positive=True); C,V=sp.symbols('C V',positive=True) # V=Vol(SU(k)/Z_k)
pi=sp.pi; two=sp.Integer(2)
def L(e): return sp.expand(sp.expand_log(sp.log(e),force=True))
VolU=2*pi*sp.sqrt(k)*V
# (instannu): 2^{-12k^2}pi^{-9k^2/2}C^{-7k^2/2}/int dvartheta, |int dvartheta|=4^{k^2} VolU(k)  [re-derived in DERIVATION.md]
A=two**(-12*k**2)*pi**(-sp.Rational(9,2)*k**2)*C**(-sp.Rational(7,2)*k**2)/(two**(2*k**2)*VolU)
Bs=two**(-6*k)*pi**(-2*k)
chi=(two**sp.Rational(3,2))**(6*k**2)                      # Xt=2 sqrt2 chi
def meas(rel): # a,theta: rel=number of generators integrated in rescaled variables
    return (sp.sqrt(2)*C**(-sp.Rational(1,2)))**(4*rel)*(C**sp.Rational(1,2))**(8*rel)
alpha=1
xcm=(sp.sqrt(k)*sp.sqrt(2)/pi)**4         # Xt^{U(1)} = sqrt(k) * xt_cm ; xt=(1/pi)sqrt(2/alpha') x
thcm=(2*pi)**8/(sp.sqrt(k))**8            # thetat^{U(1)}=sqrt(k) thetat_cm ; fermionic Jacobian inverse
mine=A*Bs*chi*meas(k**2-1)*xcm*thcm
paper=k**(-sp.Rational(7,2))*two**(-3*k**2-6*k+7)*pi**(-9*k**2-2*k-3)*(C/pi**3)**(-sp.Rational(3,2)*k**2-2)/V
print("log(mine/paper measure) =",sp.simplify(L(mine)-L(paper)),"  (expect log k => k^{-5/2} not k^{-7/2})")
Zk=lambda X:two**(3*k**2+6*k-3)*pi**(sp.Rational(9,2)*k**2+2*k-1)*C**(sp.Rational(3,2)*k**2)*sp.sqrt(k)*X*V
X=sp.Symbol('X',positive=True)
amp=mine*Zk(X)*k**2; 
print("c_k/c_1 = exp(",sp.simplify(L(amp)-L(amp.subs(k,1).subs(V,1).subs(X,1))),")")
# cluster factorisation, k=2, constant: diagonal X_ii, theta_ii orthonormal; off-diagonal one-loop
r=sp.Symbol('R',positive=True)
full=lambda kk: (two**(-14*kk**2)*pi**(-sp.Rational(9,2)*kk**2)*C**(-sp.Rational(7,2)*kk**2))
for kk in (2,3,4):
    pairs=kk*(kk-1)//2
    oneloop=(r**2*sp.sqrt(16*pi/(C*r**2))**18*(C*r/sp.sqrt(2))**16)**pairs
    ratio=full(kk)*oneloop/(2*pi)**kk/ (full(1)/(2*pi))**kk
    print("cluster k=%d: k! * (U(k) measure)/(U(1) measure)^k ="%kk,sp.simplify(ratio))
# Eguchi-Hanson bulk Euler number: sectional curvatures ds^2=dr^2/f+r^2/4(s1^2+s2^2+f s3^2), f=1-a^4/r^4
a=sp.Symbol('a',positive=True); x=sp.Symbol('x',positive=True)
# Kretschmann 384 a^8/x^12, volume of RP^3-type orbits: pi^2 x^3 dx ; chi_bulk=1/(32 pi^2) int Riem^2
t,ps=sp.symbols('theta psi'); ph=sp.Symbol('phi'); f=1-a**4/x**4
co=[x,t,ph,ps]; g=sp.zeros(4); g[0,0]=1/f
g[1,1]=x**2/4; g[2,2]=x**2/4*(sp.sin(t)**2+f*sp.cos(t)**2); g[2,3]=g[3,2]=x**2/4*f*sp.cos(t); g[3,3]=x**2/4*f
gi=sp.simplify(g.inv())
G=[[[sp.simplify(sum(gi[i,l]*(sp.diff(g[l,j],co[m])+sp.diff(g[l,m],co[j])-sp.diff(g[j,m],co[l])) for l in range(4))/2) for m in range(4)] for j in range(4)] for i in range(4)]
def Rie(i,j,m,n): return sp.diff(G[i][j][n],co[m])-sp.diff(G[i][j][m],co[n])+sum(G[i][m][l]*G[l][j][n]-G[i][n][l]*G[l][j][m] for l in range(4))
R=[[[[sp.simplify(Rie(i,j,m,n)) for n in range(4)] for m in range(4)] for j in range(4)] for i in range(4)]
# Kretschmann = R^{ab}{}_{cd} R^{cd}{}_{ab}
Rm=[[[[sum(gi[j,p]*R[i][p][m][n] for p in range(4)) for n in range(4)] for m in range(4)] for j in range(4)] for i in range(4)]
K=0
for i in range(4):
  for j in range(4):
    for m in range(4):
      for n in range(4): K+=Rm[i][j][m][n]*Rm[m][n][i][j]
K=sp.simplify(K); print("EH Riem^2 =",K)
sqrtg=x**3/8*sp.sin(t)
print("EH bulk Euler =",sp.integrate(sp.integrate(K*sqrtg,(t,0,pi))*2*pi*2*pi,(x,a,sp.oo))/(32*pi**2), "(psi period 2 pi)")
