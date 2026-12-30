"""D263 route H. One extra scalar wave: how gamma, alpha_1, alpha_2 and its speed c_S are tied together.
A  a clock (khronon) added to Einstein gravity = extra force between "active masses" T00+Tii with a pole at c_S
B  match that force, with general source T00 + a*Tii, to Will's PPN two-body Lagrangian
C  compare with the published exact PPN formulas (Foster-Jacobson Eqs 10,11; Blas-Sanctuary/Gumrukcuoglu Eq 12)
D  exact link to the cosmological G   E  control: tensor speed not 1   F  limits on the share eps
"""
import sympy as sp, numpy as np
w,k,G,al,lam,chi=sp.symbols('omega k G alpha lambda chi')
I=sp.I
# --- A. conserved source, k along z. T00=rho, T0z=-(w/k)... fixed by conservation d_mu T^{mu nu}=0
r,txx,tyy,jx,sx=sp.symbols('rho t_xx t_yy j_x s_x')
# fields ~ exp(i(k z - w t)):  -i w T^{0nu} + i k T^{z nu}=0
Tz0=w*r/k; Tzz=w*Tz0/k; Tzx=w*jx/k
T={(0,0):r,(0,3):Tz0,(0,1):jx,(1,1):txx,(2,2):tyy,(3,3):Tzz,(1,3):Tzx}
eta=sp.diag(-1,1,1,1)
Tup=sp.zeros(4)
for (i,j),v in T.items(): Tup[i,j]=v;Tup[j,i]=v
Tlo=eta*Tup*eta; tr=sum(eta[i,i]*Tup[i,i] for i in range(4))
h=16*sp.pi*G*(Tlo-eta*tr/2)/(k**2-w**2)          # harmonic gauge, box h = -16 pi G (T - eta T/2)
n=-h[0,0]/2; bz=h[0,3]; trh=h[1,1]+h[2,2]+h[3,3]
K=(-I*w*trh-2*I*k*bz)/2
X=-k**2*n-(-I*w)*K                               # nabla^2 n - dK/dt
theta=txx+tyy+Tzz
print('A1  nabla^2 n - dK/dt - 4piG(T00+Tii) =',sp.simplify(X-4*sp.pi*G*(r+theta)))
# extremise alpha|grad n'|^2-lam|K'|^2, n'=n+dchi/dt, K'=K+nabla^2 chi ; treat f and conj f as independent
nn,KK,nc,Kc,cc=sp.symbols('n K nbar Kbar chibar')
L=al*k**2*(nn-I*w*chi)*(nc+I*w*cc)-lam*(KK-k**2*chi)*(Kc-k**2*cc)
s=sp.solve([sp.diff(L,chi),sp.diff(L,cc)],[chi,cc],dict=True)[0]
Lon=sp.simplify(L.subs(s))
XX=(-k**2*nn+I*w*KK); XXc=(-k**2*nc-I*w*Kc); cS2=lam/al
print('A2  on-shell - alpha |X|^2/(k^2-w^2/cS^2) =',sp.simplify(Lon-al*XX*XXc/(k**2-w**2/cS2)),' with cS^2=lambda/alpha')
# --- B. velocities. source m(1+(1/2+a)v^2). FT of (k.v1)(k.v2)4pi/k^4 -> (v1v2-nn)/(2r)
e,a,c2=sp.symbols('epsilon a c2',positive=True)
vv,nnv,v1s,v2s=sp.symbols('v1v2 nv1nv2 v1sq v2sq')
G1=1+e
GR=lambda g,a1,a2: 1+(2*g+1)/2*(v1s+v2s)-sp.Rational(1,2)*(4*g+3+a1-a2)*vv-sp.Rational(1,2)*(1+a2)*nnv
tot=GR(1,0,0)+e*(1+(sp.Rational(1,2)+a)*(v1s+v2s)+(vv-nnv)/(2*c2))
g,a1,a2=sp.symbols('g a1 a2')
d=sp.expand(sp.series(tot/(1+e),e,0,2).removeO()-GR(g,a1,a2))
sol=sp.solve([d.coeff(v1s),d.coeff(vv),d.coeff(nnv)],[g,a1,a2],dict=True)[0]
print('B   gamma-1 =',sp.factor(sol[g]-1),' alpha1 =',sp.factor(sol[a1]),' alpha2 =',sp.factor(sol[a2]))
print('B   check alpha2-(alpha1+4(gamma-1))/8*(1-1/cS^2) =',sp.simplify(sol[a2]-(sol[a1]+4*(sol[g]-1))/8*(1-1/c2)))
print('B   Brans-Dicke (a=-1,cS=1):',{str(q):sp.simplify(v.subs({a:-1,c2:1})) for q,v in sol.items()})
print('B   frame dragging (1+gamma+alpha1/4)/2 =',sp.simplify((1+sol[g]+sol[a1]/4)/2))
# B2 second route: match the metric. V,W = Will's vector potentials; time shift lam=s*eps*Xdot/(2 cS^2) removes the retardation term
V,W,sg=sp.symbols('V W s')
g0i=-(1-e)*(sp.Rational(7,2)*V+W/2)+sg*e/(2*c2)*(V-W)
A2m=sp.solve(sp.Eq(-(1+a2)/2,sp.expand(g0i).coeff(W)),a2)[0]
sgn=sp.solve(A2m.subs(c2,1),sg)[0]                                   # sign fixed by Brans-Dicke at cS=1
A2m=sp.simplify(A2m.subs(sg,sgn)); A1m=sp.solve(sp.Eq(-(4*(1+(a-1)*e)+3+a1-A2m)/2,sp.expand(g0i.subs(sg,sgn)).coeff(V)),a1)[0]
print('B2  metric route minus Lagrangian route:',sp.simplify(sp.nsimplify(A2m-sol[a2])),sp.simplify(sp.nsimplify(A1m-sol[a1])))
# B3 add a medium that also settles around momentum density (transverse part, strength kap>=0): + kap*(v1v2+nn)/2
kap=sp.symbols('kappa'); d3=sp.expand(d+kap*(vv+nnv)/2)
s3=sp.solve([d3.coeff(v1s),d3.coeff(vv),d3.coeff(nnv)],[g,a1,a2],dict=True)[0]
print('B3  with a settling current response: alpha1 =',sp.factor(sp.nsimplify(s3[a1])),' alpha2 =',sp.simplify(sp.nsimplify(s3[a2])))
# --- C. exact published formulas
c1,cc2,c3,c4=sp.symbols('c1 c2 c3 c4')
A1=-8*(c3**2+c1*c4)/(2*c1-c1**2+c3**2)
A2=A1/2-(c1+2*c3-c4)*(2*c1+3*cc2+c3+c4)/((c1+cc2+c3)*(2-c1-c4))
c14,c123,c13=c1+c4,c1+cc2+c3,c1+c3
CS=c123*(2-c14)/(c14*(1-c13)*(2+c13+3*cc2))
rel=8*A2/A1-(1-1/CS)
print('C1  aether, c3=-c1: 8a2/a1-(1-1/cS^2) =',sp.simplify(rel.subs(c3,-c1)),' (exact in the couplings)')
al_,la=sp.symbols('alpha lam',positive=True)
kA1=-4*al_; kA2=al_/(2-al_)*(-1)*(1-al_*(1+2*la)/la)*1
kCS=la*(2-al_)/(al_*(2+3*la))
print('C2  khronon, beta=0, Eq 12 form: same combination =',sp.simplify(8*kA2/kA1-(1-1/kCS)))
# --- D. G_cosmo/G_N = (2-alpha)/(2+3 lambda)
R,x=sp.symbols('R x'); lamR=((2-al_)/R-2)/3
a2R=sp.simplify((x/8*(1-1/kCS.subs(la,lamR))).subs(al_,-x/4))
print('D   alpha2 from alpha1=x and R=Gc/GN:',sp.factor(a2R),'; minus (x/2)(2(1-R)+x)/(8(1-R)+x) =',sp.simplify(a2R-(x/2)*(2*(1-R)+x)/(8*(1-R)+x)))
# --- E. control
f=sp.lambdify((c1,cc2,c3,c4),[A1,A2,CS],'numpy'); rng=np.random.default_rng(3)
for c13v in (0,1e-15,1e-3,1e-1):
    worst=0
    for _ in range(4000):
        p=10**rng.uniform(-6,-1,3); C1,C2,C14=p; q=f(C1,C2,c13v-C1,C14-C1)
        t=8*q[1]/q[0]; worst=max(worst,abs(t-(1-1/q[2])))
    print(f'E   c13={c13v:g}: worst mismatch over 4000 random couplings {worst:.2e}')
# --- F. limits on eps=-(alpha1+4(gamma-1))/8, eps>=0
rng=np.random.default_rng(0);N=4_000_000
gam=rng.normal(2.1e-5,2.3e-5,N)
def share(a1s): 
    x=-(a1s+4*gam)/8; x=x[x>=0]; return np.quantile(x,.95),x.size/N
u=rng.normal(size=N); psr=-.4e-5+np.where(u>0,u*3.7e-5/1.96,u*3.1e-5/1.96)
llr=rng.normal(-.7e-4,1.8e-4/1.96,N)
for nme,a1s in (('pulsar a1',psr),('lunar a1',llr)):
    q,fr=share(a1s); print(f'F   {nme}: eps < {q:.2e} (95%, flat prior eps>=0; {fr:.2f} of the unconstrained weight is there)')
print('F   gamma free (a unknown) is what weakens it; at gamma=1 exactly the pulsar 95% edge gives eps <',f'{3.5e-5/8:.1e}')
for cs in (.1,.5,1.0001,1.01,1.1,2,10,1e3):
    z=abs(1-1/cs**2); print(f'F   cS={cs:g}: |a2|<1.6e-9 -> eps<{1.6e-9/z:.1e};  solar |a2|<2.4e-7 -> eps<{2.4e-7/z:.1e}')
print('F   to have eps=5e-6 with |a2|<1.6e-9 needs |cS-1| <',f'{1.6e-9/5e-6/2:.1e}')
