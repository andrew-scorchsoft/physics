"""Route A signs: exact algebra. Run: python a_signs_symbolic.py (a few seconds).
1 reduced energies of each constraint  2 uniqueness of the two-derivative potential
3 when the vector and curvature constraints are compatible  4 the boost condition on the velocity law."""
import itertools
import numpy as np, sympy as sp
A,B,v,k,q,s,p,r=sp.symbols('A B v k q s p r',real=True)
print("1. k along z. H_K = A/2 pi_ij^2 + B/2 pi^2")
# longitudinal: pi_zz=p/k fixed, transverse trace 2s free
EL=A/2*(p**2+2*s**2)+B/2*(p+2*s)**2
s0=sp.solve(sp.diff(EL,s),s)[0]
print("   longitudinal: s* =",sp.simplify(s0),"  E/(A p^2/2) =",sp.factor(sp.simplify(EL.subs(s,s0)/(A*p**2/2))))
lam=sp.symbols('lambda')
print("   same with B=-A*lam/(3lam-1):",sp.simplify((EL.subs(s,s0)/(A*p**2/2)).subs(B,-A*lam/(3*lam-1))))
print("   transverse: pi_xz=q/k, E = A q^2/k^2, no B")
# curvature constraint: h transverse block
hxx,hyy,hxy=sp.symbols('hxx hyy hxy',real=True)
V=-v*k**2*(hxx*hyy-hxy**2)
T,plus=sp.symbols('T h_plus',real=True)
print("   V2 with hxx=T/2+h+, hyy=T/2-h+ :",sp.expand(V.subs({hxx:T/2+plus,hyy:T/2-plus})))

print("2. degree-n quadratic potentials V_ab(k) on Sym^2, killed by h=k xi+xi k. No lattice symmetry assumed.")
pairs=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]
def dim(n,anti):
    mons=[m for m in itertools.product(range(n+1),repeat=3) if sum(m)==n]
    ab=[(a,b) for a in range(6) for b in range(a+(1 if anti else 0),6)]
    un=[(x,m) for x in ab for m in mons]
    rows=[]; rng=np.random.default_rng(0)
    for _ in range(60):
        kk=rng.normal(size=3); mv=[np.prod(kk**np.array(m)) for m in mons]
        for xi in np.eye(3):
            g=np.outer(kk,xi)+np.outer(xi,kk); gv=[g[i,j] for i,j in pairs]
            R=np.zeros((6,len(un)))
            for c,((a,b),m) in enumerate(un):
                w=mv[mons.index(m)]
                R[a,c]+=w*gv[b]
                if a!=b: R[b,c]+=(-1 if anti else 1)*w*gv[a]
            rows.append(R)
    sv=np.linalg.svd(np.vstack(rows),compute_uv=False)
    return len(un)-(sv>1e-9*sv[0]).sum()
for n,anti in((0,False),(1,True),(2,False),(3,True),(4,False)): print(f"   degree {n}: number of independent invariants = {dim(n,anti)}")

print("3. variation of H_K under pi -> pi+(k_i k_j - delta k^2) f, given k_j pi_ij=0:")
f=sp.symbols('f'); pxx,pyy,pxy=sp.symbols('pxx pyy pxy')
P=sp.Matrix([[pxx,pxy,0],[pxy,pyy,0],[0,0,0]]); G=sp.diag(-k**2*f,-k**2*f,0)
HK=lambda M:A/2*sum(x**2 for x in M)+B/2*M.trace()**2
print("   ",sp.factor(sp.expand(HK(P+G)-HK(P)))," -> zero only for B=-A/2")
# rate of change of C(h)=d_i d_j h_ij - lap h
full=sp.Matrix(3,3,lambda i,j:sp.Symbol(f"p{min(i,j)}{max(i,j)}")); K=sp.Matrix(sp.symbols('k0:3'))
hd=A*full+B*sp.eye(3)*full.trace()
C=-(K.T*hd*K)[0]+(K.T*K)[0]*hd.trace()
div2=-(K.T*full*K)[0]
print("    dC/dt - A d_i d_j pi_ij  at B=-A/2:",sp.expand((C-A*div2).subs(B,-A/2)))

print("4. boost condition {K_i,H}=P_i at order 1/c^2, H1=-(Gm1m2/r) a (v1^2+v2^2)+(G/r)[b p1.p2+d (n.p1)(n.p2)]")
m1,m2,a,b,d=sp.symbols('m1 m2 a b d')
x1=sp.Matrix(sp.symbols('x1:4'));x2=sp.Matrix(sp.symbols('y1:4'));p1=sp.Matrix(sp.symbols('p1:4'));p2=sp.Matrix(sp.symbols('q1:4'))
D=x1-x2; R=sp.sqrt(D.dot(D)); n=D/R
H0=p1.dot(p1)/2/m1+p2.dot(p2)/2/m2-m1*m2/R
H1=-p1.dot(p1)**2/8/m1**3-p2.dot(p2)**2/8/m2**3-m1*m2/R*a*(p1.dot(p1)/m1**2+p2.dot(p2)/m2**2)+(b*p1.dot(p2)+d*n.dot(p1)*n.dot(p2))/R
K0=m1*x1+m2*x2; K1=p1.dot(p1)/2/m1*x1+p2.dot(p2)/2/m2*x2-m1*m2/2/R*(x1+x2)
def PB(f,g):
    return sum(sp.diff(f,x)*sp.diff(g,y)-sp.diff(f,y)*sp.diff(g,x) for X,Y in((x1,p1),(x2,p2)) for x,y in zip(X,Y))
rng=np.random.default_rng(1); allv=[*x1,*x2,*p1,*p2,m1,m2]; M=[];rhs=[]
for i in range(3):
    e=PB(K0[i],H1)+PB(K1[i],H0); zero={a:0,b:0,d:0}
    fs=[sp.lambdify(allv,g) for g in (sp.diff(e,a),sp.diff(e,b),sp.diff(e,d),e.subs(zero))]
    for _ in range(12):
        w=rng.uniform(.5,2,14); row=[float(g(*w)) for g in fs]; M.append(row[:3]); rhs.append(-row[3])
M=np.array(M);rhs=np.array(rhs); x,_,rank,_=np.linalg.lstsq(M,rhs,rcond=None)
u,sv,vt=np.linalg.svd(M); null=vt[-1]/vt[-1][0]
print("    rank",(sv>1e-9*sv[0]).sum(),"particular (a,b,d)=",x.round(9),"residual",abs(M@x-rhs).max(),"null direction",null.round(9))
print("    so b=2a+1/2, d=1/2:",round(x[1]-2*x[0],9),round(x[2],9),"; Einstein a=3/2 -> b=7/2")

print("5. Drop the symmetry of pi: three ordinary photons whose charges are P_x,P_y,P_z. H=A/2 sym^2+D/2 antisym^2+B/2 trace^2")
D_,y=sp.symbols('D y',positive=True); Aa=sp.symbols('A_',positive=True)
E=Aa*((q+y)/2)**2+D_*((q-y)/2)**2; y0=sp.solve(sp.diff(E,y),y)[0]
print("    transverse P energy/(P^2/k^2) =",sp.factor(sp.simplify(E.subs(y,y0)/q**2)),"(D->oo gives A, A=D gives A/2 = Coulomb)")
print("    velocity law: 4 p1.p2 from equal photons minus scalar delay (p1.p2-(n.p1)(n.p2))/2 = 7/2 p1.p2 + 1/2 (n.p1)(n.p2)")
T00=sp.symbols('T00'); t0=sp.symbols('a1:4'); tt=sp.Matrix(3,3,lambda i,j:sp.Symbol(f"t{min(i,j)}{max(i,j)}"))
P2=sum(x**2 for x in t0); S2=sum(x**2 for x in tt); tr=tt.trace()
GR=T00**2-2*P2+S2-sp.Rational(1,2)*(T00-tr)**2
med=sp.Rational(1,2)*(T00+tr)**2+2*(S2-P2)
print("    exchange, medium minus Einstein =",sp.simplify(med-GR-(S2+tr**2)),"+ T_ij T_ij + T_ii^2")
# radiation by a circular binary: T_ij ~ (1,i,0)x(1,i,0), conserved: T0i=n_j T_ij, T00=n_i n_j T_ij
th=sp.symbols('theta'); n=sp.Matrix([sp.sin(th),0,sp.cos(th)]); e=sp.Matrix([1,sp.I,0]); Q=e*e.T
ab=lambda z:sp.simplify(sum(sp.Abs(w)**2 for w in z))
S=4; V1=ab(Q*n); Z=sp.simplify(sp.Abs((n.T*Q*n)[0])**2); av=lambda g:sp.integrate(sp.expand_trig(sp.simplify(g))*sp.sin(th),(th,0,sp.pi))/2
g=av(S-2*V1+Z/2); m=av(2*S-2*V1+Z/2)
print("    power radiated by a circular pair, medium/Einstein =",sp.nsimplify(m/g))
# wave speeds of three photons, V=1/2 sum_a |curl A^a|^2, k along z
k3=np.array([0,0,1.]); cur=np.array([[0,-1,0],[1,0,0],[0,0,0.]]); M=np.kron(np.eye(3),cur.T@cur)
print("    squared frequencies /k^2 of A_j^a:",np.linalg.eigvalsh(M).round(12)," six waves (helicity 2,-2,1,-1,0,0) + three gauge")
