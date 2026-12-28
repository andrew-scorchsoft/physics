"""Referee's own checks (written without reusing the repo's code). Run: python ref_check.py"""
import sympy as sp, numpy as np
from scipy.integrate import solve_ivp, quad
print('--- 1. counterexample')
# curvature straight from the metric dl^2+r^2 dOm+f^2 dphi^2, with rho as coordinate
x=sp.symbols('rho',positive=True); al,be=sp.Function('alpha')(x),sp.Function('beta')(x)
th,ps,ph=sp.symbols('theta psi phi')
def ricci(g,X):
    n=len(X); gi=g.inv()
    G=[[[sum(gi[i,l]*(g[l,j].diff(X[k])+g[l,k].diff(X[j])-g[j,k].diff(X[l])) for l in range(n))/2 for k in range(n)] for j in range(n)] for i in range(n)]
    return sp.Matrix(n,n,lambda j,k:sp.simplify(sum(G[i][j][k].diff(X[i])-G[i][j][i].diff(X[k])+sum(G[i][i][l]*G[l][j][k]-G[i][k][l]*G[l][j][i] for l in range(n)) for i in range(n))))
g=sp.diag(1/(al*be),x**2,x**2*sp.sin(th)**2,al); Rc=ricci(g,[x,th,ps,ph]); gi=g.inv()
scal=sp.simplify(sum(gi[i,i]*Rc[i,i] for i in range(4)))
H=4*al+x*al.diff(x); Y=x*H**2*be
bp=sp.solve(scal,be.diff(x))[0]
print('Y eq residual:',sp.simplify(Y.diff(x).subs(be.diff(x),bp)-4*H-3*al.diff(x)/H*Y))
print('R_thth =',sp.expand(Rc[1,1]),' (at alpha=0: 1 - rho alpha\' beta)')
R2=1/8; a=lambda r:(3-r**-2-2*np.exp(-49*(r-1)))/3; a1=lambda r:(2*r**-3+98*np.exp(-49*(r-1)))/3; a2=lambda r:(-6*r**-4-4802*np.exp(-49*(r-1)))/3
print('R_thth(bubble)=',1-4/(R2*a1(1.)))
# E via Y, with y=Y-16rho-(slow part) integrated in s=ln(rho-1+c)
def EY(a,a1,R2,al1=0.,X=1e6,c=.01):
    def f(s,y):
        d=np.exp(s); r=1-c+d; h=4*a(r)+r*a1(r); return [d*(4*h-16+3*a1(r)/h*(y[0]+16*r))]
    s=solve_ivp(f,[np.log(c),np.log(X)],[4/R2-16],method='LSODA',rtol=1e-11,atol=1e-10); return (16*al1-s.y[0,-1])/32, s
E,s=EY(a,a1,R2); print('E (Y equation) =',E)
# E via the metric itself: solve HL's linear beta equation h2 beta'+h1 beta=1 and read m+mu off the metric
def Emet(X):
    h1=lambda r:a(r)+2*r*a1(r)+r*r*a2(r)/2; h2=lambda r:r*(a(r)+r*a1(r)/4)
    f=lambda s,y:[np.exp(s)*(1-h1(.99+np.exp(s))*y[0])/h2(.99+np.exp(s))]
    s=solve_ivp(f,[np.log(.01),np.log(X)],[4/(R2*a1(1.)**2)],method='LSODA',rtol=1e-12,atol=1e-14,dense_output=True)
    r=.99+X; r=.99+np.exp(s.t); b=s.y[0]; assert (b>0).all()
    r,b=r[-1],b[-1]; return (r/2)*(1/(a(r)*b)-1)+(r/4)*(a(r)-1), s
print('E (beta equation, metric at rho=1e3,1e4,1e5) =',[round(Emet(X)[0],5) for X in(1e3,1e4,1e5)])
rr=np.linspace(1,50,200001); print('min alpha (rho>1), min alpha\', min H:',a(rr)[1:].min(),a1(rr).min(),(4*a(rr)+rr*a1(rr)).min())
print('int(1-alpha)=',quad(lambda t:1-a(1+t),0,np.inf,limit=500)[0],' 17/49=',17/49,' bound E<=',-(32-12-12*17/49)/32)
print('--- gentler examples: alpha=[1-1/rho^2+k e(1-exp(-(rho-1)/e))]/(1+k e), widest layer e with E<0 and shrinking')
best=(0,)
for R2t in np.geomspace(.01,1.2,30):
    for e in np.geomspace(.02,3,40):
        k=(4.04/R2t-2)/(1-4.04/R2t*e) if 4.04/R2t*e<1 else None   # alpha'(1)=(2+k)/(1+ke)=1.01*4/R2
        if k is None or k<=0: continue
        N=1+k*e; A=lambda r:(1-r**-2+k*e*(-np.expm1(-(r-1)/e)))/N; A1=lambda r:(2*r**-3+k*np.exp(-(r-1)/e))/N
        En=EY(A,A1,R2t,X=1e5)[0]
        if En<0 and e/max(1e-9,R2t**.5)>best[0]: best=(e/R2t**.5,e,R2t,k,En)
print('widest found (e/R, e, R^2, k, E):',best)
print('--- 2. mass function, general moving round data (own route: constraints only)')
l=sp.symbols('l'); r,f,Kl,Kt,Kp=[sp.Function(n)(l) for n in('r','f','Kl','Kt','Kp')]
R4=-4*r.diff(l,2)/r-2*f.diff(l,2)/f-4*r.diff(l)*f.diff(l)/(r*f)+2*(1-r.diff(l)**2)/r**2
ham=R4+(Kl+2*Kt+Kp)**2-Kl**2-2*Kt**2-Kp**2
mom=Kl*(2*r.diff(l)/r+f.diff(l)/f)-2*Kt*r.diff(l)/r-Kp*f.diff(l)/f-2*Kt.diff(l)-Kp.diff(l)
S=r*sp.sqrt(f); Sd=S*(Kt+Kp/2); M=S/2*(1-(S.diff(l)**2-Sd**2)/f)
sub={r.diff(l,2):sp.solve(ham,r.diff(l,2))[0]}; subK={Kt.diff(l):sp.solve(mom,Kt.diff(l))[0]}
dM=sp.expand(M.diff(l)).subs(subK).subs(sub)
T=sp.Rational(3,8)*S**2/f*(S.diff(l)*((f.diff(l)/f)**2+Kp**2)-2*Sd*Kp*f.diff(l)/f)
print("M' - (3/8)(S^2/f)[S'(p^2+q^2)-2 Sdot p q] =",sp.simplify(dM-T),'; p=f\'/f, q=K_phi; >=0 whenever S\'>|Sdot|')
print('--- random round data with a throat: E against S_h/2 (uses the identity above, so a weak test; section 3 is the independent one)')
rng=np.random.default_rng(1)
def one(amp,move):
    # integrate outwards from a marginal surface, choosing p=f'/f, q=Kphi, Kl freely; unknown r (via S), Kt
    c=rng.normal(size=(3,4))*amp; cen=rng.uniform(1,6,4); wid=rng.uniform(.4,2,4)
    # areal-type gauge in Einstein frame: S as coordinate, M(S), sigma=ln f. static: dM/dS=(3/8)S^2 (1-2M/S) sigma_S^2 ; moving: + pi^2
    sg=lambda S:sum(c[0]*np.exp(-((S-cen)/wid)**2)); pi=lambda S:move*sum(c[1]*np.exp(-((S-cen)/wid)**2))
    fun=lambda S,y:[3/8*S*S*((1-2*y[0]/S)*sg(S)**2+pi(S)**2)]
    so=solve_ivp(fun,[1,40],[.5],rtol=1e-9,atol=1e-11); m=so.y[0]; trapped=[t for t,v in zip(so.t,m) if 2*v>=t*(1-1e-12)]
    return m[-1]/(max(trapped)/2)
for amp in(1e-3,.1,1.):
    v=[one(amp,mv) for mv in(0,1) for _ in range(300)]; print(' amp %g: min E/(S_h/2) = %.6f'%(amp,min(v)))
print('--- 3. Yoshino 2501.11642, from the formulas in Sec. III and V only')
R,Mm,rm,rb=sp.symbols('r M r_m r_B',positive=True)
A1=(rm**2-rb**2)/(rb+Mm/2); A2=-rb*(rm**2+Mm*rb/2)/(rb+Mm/2); F=1+A1/R+A2/R**2; O=1+Mm/R+rm**2/R**2
lap=lambda h:h.diff(R,2)+2*h.diff(R)/R
print('constraint residual:',sp.simplify(O*lap(F)+F*lap(O)-O.diff(R)*F.diff(R)))
D=lambda h:h.diff(R)/O; rad=R*O; ff=F/O
print('slope of sphere radius at bubble:',sp.factor(D(rad).subs(R,rb)),' (smooth needs 0)')
print('(r-r_B) x sectional curvature K(theta,chi) at bubble:',sp.factor(sp.limit((R-rb)*(-D(ff)*D(rad)/(ff*rad)),R,rb)))
A3=(R**2*F*O).subs(rm,rb); print('smooth case r_min=r_B: M_ADM=M/2; d ln A3/dr =',sp.factor(sp.together(sp.diff(sp.log(A3),R))),'(>0 for r>r_B: no horizon)')
S,r0,r1=sp.symbols('S r0 r1',positive=True); q=-(2*r1-r0*S)/(2*(r1-r0)*r0)
print('Sec. V: slope of ln(Psi^2 r) at bubble =',sp.factor(2*q+1/r0),' -> smooth only if S=1+r1/r0 (=4 for r0=1,r1=3; Fig. of S shows about 3.5 to 4.7, varying)')
def ratio(rB,qq,flip):
    a1_=(qq*qq-rB*rB)/(rB+.5); a2_=-rB*(qq*qq+rB/2)/(rB+.5); En=.5+(qq*qq-rB*rB)/(2*rB+1)
    p=np.polymul([1,a1_,a2_],[1,1,qq*qq]); rt=np.roots(np.polysub(np.polymul(np.polyder(p),[1,0]),2*p)); rt=rt[abs(rt.imag)<1e-9].real; rt=rt[rt>rB]
    if not len(rt): return np.nan,En
    y=rt.max(); pa=np.polymul([1,a1_,-a2_ if flip else a2_],[1,1,qq*qq]); return np.polyval(pa,y)/y**2/(4*En*En),En
v=[ratio(b,z,0) for b in np.concatenate([np.geomspace(1e-7,.02,60),np.linspace(.02,3,200)]) for z in np.concatenate([np.linspace(.01,3,300),np.geomspace(3,300,60)])]
v=np.array([w for w in v if w[0]==w[0]]); print('horizons found %d; min M_ADM/M %.4f; max area ratio %.5f'%(len(v),v[:,1].min(),v[:,0].max()))
for z,lev,rd in[(12,.2,.52),(12,.4,1.29),(12,.6,1.80),(1.8,.8,.079),(1.8,1.,.170),(1.8,1.2,.221)]:
    out=[]
    for fl in(0,1):
        bs=np.linspace(1e-6,2.2,6000); w=np.array([ratio(b,z,fl)[0] for b in bs]); out.append([round(float(bs[i]),3) for i in range(len(bs)-1) if (w[i]-lev)*(w[i+1]-lev)<0])
    print('r_min/M=%g level %.1f: read off plot %.3f; formulas %s; a_2 flipped in the area only %s'%(z,lev,rd,*out))
