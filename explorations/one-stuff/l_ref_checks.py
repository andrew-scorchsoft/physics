"""L-REFEREE checks (D263). Independent of r_break_lightcone.py. Units c=1, k along z.
1. General constant-numerator exchange on shell: helicity weights and the excess.
2. Counterexample: linearised GR with h_ij restricted to psi*delta_ij (local action, no wave)
   reproduces the full GR exchange minus its helicity-2 part, for every conserved source.
3. Angle average used for the circular-orbit power. A TT field of weight lam gives lam times Einstein.
4. Lorentz-invariant exchange matched at 1PN is Einstein's; the eta, delta family is not Lorentz invariant.
5. Without 1PN matching, healthy spin-2 plus spin-0 can radiate LESS than Einstein at fixed G_N."""
import sympy as sp
w,k=sp.symbols('w k',positive=True)
eta,de,lam,al,f,b,a=sp.symbols('eta delta lambda alpha f b a',real=True)
# --- 1
p,q,x,y,m,c=sp.symbols('p q x y m c',real=True)   # Tzz, Txx+Tyy, Tzx, Tzy, (Txx-Tyy)/2, Txy
S=p+q; TT=p**2+q**2/2+2*m**2+2*c**2+2*x**2+2*y**2
N=lambda d,e:p**2+2*p*S-4*(p**2+x**2+y**2)+d*S**2+e*TT
gr=sp.expand(N(-1,2)); ge=sp.expand(N(-1+de,2+eta))
print('1. GR on shell   :',sp.factor(gr))
print('   helicity-1    :',ge.coeff(x,2),'  helicity-2:',ge.coeff(c,2))
H=sp.hessian(ge,(p,q))/2; print('   det helicity-0:',sp.factor(H.det()))
print('   excess identity residual:',sp.simplify(ge-gr-(eta*(TT-S**2/3)+(de+eta/3)*S**2)))
# --- 2. Fierz-Pauli quadratic form, fields h_{mu nu}(w,k), metric (-+++)
g=sp.diag(-1,1,1,1); kd=sp.Matrix([-w,0,0,k]); ku=g*kd; k2=(kd.T*ku)[0]
h=sp.Matrix(4,4,lambda i,j:sp.Symbol('h%d%d'%(min(i,j),max(i,j)),real=True))
def FP(h):
    hu=g*h*g; tr=sum(g[i,i]*h[i,i] for i in range(4))
    dv=h*ku                                   # k^mu h_mu nu
    s=sum(h[i,j]*hu[i,j] for i in range(4) for j in range(4))
    return sp.expand(-k2*s/2+(dv.T*g*dv)[0]-(ku.T*dv)[0]*tr+k2*tr**2/2)
r,gx,gy,Tt,t1,t2=sp.symbols('rho g_x g_y T_t t1 t2',real=True)  # independent conserved source data
u=w/k; T=sp.zeros(4,4)                         # contravariant T^{mu nu}; k g_z=w rho, k T_iz=w g_i
T[0,0]=r;T[0,3]=T[3,0]=u*r;T[3,3]=u**2*r
T[0,1]=T[1,0]=gx;T[0,2]=T[2,0]=gy;T[1,3]=T[3,1]=u*gx;T[2,3]=T[3,2]=u*gy
T[1,1]=Tt/2+t1;T[2,2]=Tt/2-t1;T[1,2]=T[2,1]=t2
assert sp.simplify(kd.T*T)==sp.zeros(1,4)
Tl=g*T*g; trT=sum(g[i,i]*T[i,i] for i in range(4))
GR=2*sum(T[i,j]*Tl[i,j] for i in range(4) for j in range(4))-trT**2
GR=sp.expand(sp.simplify(GR/(k**2-w**2)))
print('2. GR exchange, conserved sources:',sp.collect(sp.expand(sp.simplify(GR-4*(t1**2+t2**2)/(k**2-w**2))),[r,gx,gy,Tt]),' + 4(t1^2+t2^2)/(k^2-w^2)')
n,nx,ny,nz,ps=sp.symbols('n n_x n_y n_z psi',real=True)
hr=sp.Matrix([[n,nx,ny,nz],[nx,ps,0,0],[ny,0,ps,0],[nz,0,0,ps]])
src=sum(hr[i,j]*T[i,j] for i in range(4) for j in range(4))
A=FP(hr)+src; v=[n,nx,ny,nz,ps]
sol=sp.solve([sp.diff(A,s) for s in v],v,dict=True)[0]
val=sp.simplify(A.subs(sol)); val=sp.expand(sp.simplify(val))
print('   free symbols left (residual gauge) in on-shell action:',val.free_symbols&set(v))
R=sp.simplify(4*val-(GR-4*(t1**2+t2**2)/(k**2-w**2)))   # normalisation fixed by the Newtonian term
print('   ratio of Newton terms:',sp.simplify(sp.expand(val).coeff(r,2).subs(w,0)*k**2),'; residual after matching:',R)
# --- 3 power on a circular orbit: helicity-2 share lam ; excess family
th,ph=sp.symbols('theta phi')
print('3. average of N over directions for a trace-free T with T:T=1 -> GR 4/5, excess eta => ratio',1+eta*sp.Rational(5,4))
nn=sp.Matrix([sp.sin(th)*sp.cos(ph),sp.sin(th)*sp.sin(ph),sp.cos(th)]);Q=sp.diag(1,-1,0)/sp.sqrt(2);P=sp.eye(3)-nn*nn.T
L=2*((P*Q*P*Q).trace()-(P*Q).trace()**2/2)
print('   check GR average:',sp.simplify(sp.integrate(sp.integrate(sp.expand(L)*sp.sin(th),(ph,0,2*sp.pi)),(th,0,sp.pi))/(4*sp.pi)))
# --- 4  e T_mn T^mn + d T^2 : rho rho, rho S, g g
e_,d_=sp.symbols('e d'); print('4.',sp.solve([e_+d_-1,-d_-1],[e_,d_]),' then g.g coefficient -2e = -4')
# --- 5  Brans-Dicke type, G_N fixed, equal sensitivities: spin-2 share 1-s, spin-0 share s on the 4-trace (q on shell)
s=sp.symbols('s'); qavg=sp.integrate(sp.integrate(sp.expand((nn.T*Q*nn)[0]**2)*sp.sin(th),(ph,0,2*sp.pi)),(th,0,sp.pi))/(4*sp.pi)
print('5. circular orbit, spin-2 plus spin-0 at fixed G_N: P/P_GR =',sp.expand((1-s)+s*qavg/sp.Rational(4,5)),'(below 1 for s>0)')
