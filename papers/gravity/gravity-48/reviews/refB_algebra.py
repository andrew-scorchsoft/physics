"""Referee B. Independent checks that need no positivity scan. About 20 s. Own code; only functionals.json is read from the paper.
A: the sum rules at y=1 against published massive-gravity results (1601.04068 eq 29 and 2304.02550 eqs 17-22).
B: the crossing rule with spin, tested on random Lorentz-invariant contact amplitudes built here.
C: the closed-form certificate, symbolically, with moments from exact integrals, and the table of failure points.
D: the low-energy side of the three functionals, maximised over beta_-, beta_+ and y."""
import json,os,itertools,numpy as np,sympy as sp
from scipy.special import j0,jv
from scipy.optimize import brentq
from scipy.linalg import expm
R=sp.Rational;y,b,bp,c3,d5,T,l,w,v,pA,pB=sp.symbols('y b bp c3 d5 T l w v pA pB',real=True);Q=(1-y**2)/4
RULE={'00':((y+b)**2/4,R(7,18)-R(5,18)*b**2-bp/9,(3+3*b**2+2*y*b-8*bp)/72),'10':((y+b)*(2*y+b)/8,R(1,3)-b**2/16-y*b/24-bp/12,(4+b**2-4*bp)/96),
 '11':((2*y+b)**2/16,R(1,4)-b**2/12-bp/16,b**2/64),'20':(y*(y+b)/2,(1-y*b)/6,0),'21':(y*(2*y+b)/4,0,0),'22':(y**2,0,0)}
# A
sub={y:1,b:3-12*c3,bp:3-24*c3-96*d5};z0=lambda h:sp.expand((RULE[h][0]+RULE[h][1]).subs(sub));g=lambda h:sp.expand(RULE[h][2].subs(sub))
pub0={'00':R(2,9)*(7-6*c3-18*c3**2+48*d5),'10':R(1,48)*(91-312*c3+432*c3**2+384*d5),'11':R(1,8)*(7-24*c3**2+48*d5)}
pub1={'00':(1-4*c3+36*c3**2+64*d5)/6,'10':(1+24*c3+144*c3**2+384*d5)/96,'11':9*(1-4*c3)**2/64}
print("A. y=1 agrees with the published a_2(0) and slopes for 00, 10, 11:",all(sp.expand(z0(h)-pub0[h])==0 and sp.expand(g(h)-pub1[h])==0 for h in pub0),"(map: beta_-=3-12c3, beta_+=3-24c3-96d5)")
# B: polarisations by boosting and rotating rest-frame tensors with explicit Lorentz matrices
eta=np.diag([1.,-1,-1,-1]);h=range(2,-3,-1)
def legs(s,t):
    """in 1 along +z, 2 along -z, out 3 at angle theta, 4 opposite (Jacob-Wick: second particle = rotation by pi about y); all contravariant"""
    s=complex(s);E=np.sqrt(s)/2;p=np.sqrt(s-4)/2;c=1+2*t/(s-4);S=np.sqrt(-t+0j)*2/np.sqrt(s-4)*np.sqrt(1+t/(s-4))
    Bz=np.eye(4,dtype=complex);Bz[0,0]=Bz[3,3]=E;Bz[0,3]=Bz[3,0]=p
    Ry=lambda c,s_:np.array([[1,0,0,0],[0,c,0,s_],[0,0,1,0],[0,-s_,0,c]],complex)
    e1={1:np.array([0,-1,-1j,0])/2**.5,0:np.array([0,0,0,1.+0j]),-1:np.array([0,1,-1j,0])/2**.5}
    def ten(L,cj):
        e={k:L@(a.conj() if cj else a) for k,a in e1.items()};O=lambda a,b:np.outer(e[a],e[b])
        return {2:O(1,1),1:(O(1,0)+O(0,1))/2**.5,0:(O(1,-1)+O(-1,1)+2*O(0,0))/6**.5,-1:(O(-1,0)+O(0,-1))/2**.5,-2:O(-1,-1)}
    L=[Bz,Ry(-1,0)@Bz,Ry(c,S)@Bz,Ry(c,S)@Ry(-1,0)@Bz];r=np.array([1,0,0,0.])
    P=[sg*(l_@r) for sg,l_ in zip((1,1,-1,-1),L)];return P,[ten(l_,k>1) for k,l_ in enumerate(L)]
rng=np.random.default_rng(3);co=rng.normal(size=6)
def contact(P,e):
    """random crossing-symmetric (1<->2,3<->4,1<->3...) sum: symmetrised over all 24 orderings"""
    X=[a@eta for a in e];Pl=[p@eta for p in P];o=0
    for i,j,k,m in itertools.permutations(range(4)):
        tr2=np.trace(X[i]@X[j])*np.trace(X[k]@X[m]);sij=P[i]@Pl[j]
        q=lambda a,M,b_:Pl[a]@M@P[b_]
        o+=co[0]*tr2+co[1]*np.trace(X[i]@X[j]@X[k]@X[m])+co[2]*tr2*sij+co[3]*q(j,X[i],k)*np.trace(X[j]@X[k]@X[m])+co[4]*q(j,X[i]@X[j],k)*np.trace(X[k]@X[m])+co[5]*q(j,X[i],k)*q(i,X[j],m)*np.trace(X[k]@X[m])
    return o
amp=lambda s,t,a,b_,c_,d:contact(*(lambda P,e:(P,[e[0][a],e[1][b_],e[2][c_],e[3][d]]))(*legs(s,t)))
Jm=np.zeros((5,5));
for i,mm in enumerate((1,0,-1,-2)): Jm[i,i+1]=np.sqrt(6-mm*(mm+1))
d2=lambda c:expm(-c*(Jm-Jm.T)/2).real
err=0
for u,t in((60.,-13.),(300.,-45.)):
    s=4-t-u;U=np.array([[amp(u,t,*p,*r) for r in itertools.product(h,h)] for p in itertools.product(h,h)]);chi=np.arcsin(2*np.sqrt(-t)/np.sqrt((u+t)*(u-4)))
    for a,b_ in((0,0),(1,0),(1,1),(2,0),(2,1),(2,2),(1,-1)):
        V=lambda c:np.outer(d2(c)[:,2-a],d2(c)[:,2+b_]).ravel();D=amp(s,t,a,b_,a,b_);err=max(err,abs(V(chi)@U@V(-chi)-D)/abs(D))
print("B. crossing rule on random contact amplitudes, worst relative error %.0e"%err)
# C
u=sp.symbols('u',positive=True);A=2/sp.pi*(sp.acos(u)-u*sp.sqrt(1-u*u));Bf=2/sp.pi*(sp.acos(u)-u*sp.sqrt(1-u*u)*(3-2*u*u))
x_,W_=np.polynomial.legendre.leggauss(400);th=(x_+1)*np.pi/4;Wt=W_*np.pi/4;U=np.sin(th);Wu=Wt*np.cos(th) # u=sin(theta): removes the end-point square root
fA,fB=sp.lambdify(u,A,'numpy')(U),sp.lambdify(u,Bf,'numpy')(U);I=lambda f:(Wu*f).sum()
print("C. moments",[round(I(f),12) for f in(U*fA,U**3*fA,U*fB,U**3*fB,(fA-1)/U+0*U,(fB-1)/U)],"want",[1/8,1/32,0,-1/64,-.5-np.log(2),-1.25-np.log(2)])
print("   squares: worst error to z=40: %.0e"%max(max(abs(I(U*fA*j0(2*z*U))-.5*(jv(1,z)/z)**2),abs(I(U*fB*j0(2*z*U))-(jv(2,z)/z)**2)) for z in np.linspace(.05,40,300)))
S_=lambda k,m1,m3,p,kk:RULE[k][0]*p+Q*(l-kk)+RULE[k][1]*m1*T-RULE[k][2]*m3*T**2
S=S_('10',R(1,8),R(1,32),pA,R(1,2))+w*S_('00',0,-R(1,64),pB,R(5,4))+v*S_('11',R(1,8),R(1,32),pA,R(1,2));ws=sp.solve(sp.diff(sp.expand(S),bp),w)[0];S=sp.expand(S.subs(w,ws))
line=-5*T**2/6144+29*T/768+Q*((R(7,4)-6/T)*l-R(1,2)-R(5,4)*(R(3,4)-6/T))+y**2/4*(pA+(R(3,4)-6/T)*pB)
print("   w =",sp.factor(ws),"; line formula exact:",sp.simplify(S.subs({b:0,v:0})-line)==0,"; T^2 part v=1/2 exact:",sp.simplify(S.subs(v,R(1,2)).coeff(T,2)+(5-2*y*b+b*b/2)/6144)==0)
Sn=sp.lambdify((y,b,T,l,pA,pB,v),S);ps=lambda f,t:t*I(U*f/(1+t*U*U));Lg=lambda t,lg:lg+.5*np.log(t)+np.euler_gamma-2*np.log(2)
def mx(t,lg,vv,Y):
    a=(t,Lg(t,lg),ps(fA,t),ps(fB,t),vv);f0,f1,f2=(Sn(Y,k,*a) for k in(0.,1.,-1.));qa=(f1+f2)/2-f0;return np.max(np.where(qa<0,f0-((f1-f2)/2)**2/(4*qa),np.inf)) if vv else np.max(f0)
Yall=np.linspace(-1,1,4001)
def last(lg,vv,Y):
    """largest T with S>=0 on a scan to 5000 (so that S<0 for every larger T scanned)"""
    g=np.geomspace(8.01+6*vv,5000,1500);s=np.array([mx(t,lg,vv,Y) for t in g]);i=np.where(s>=0)[0].max();return g[i+1]
print("   last |t| with S>=0. line, v=0:",*["%.0f"%last(*a) for a in((0,0,np.array([1.])),(75,0,np.array([.98])),(75,0,Yall),(140,0,Yall))],"| all couplings, v=1/2:",*["%.0f"%last(*a) for a in((0,.5,np.array([1.])),(75,.5,np.array([.98])),(75,.5,Yall),(140,.5,Yall))])
print("   sign of y: the same with y=-0.98 (M_f << M_g), log 75: line %.0f, all %.0f"%(last(75,0,np.array([-.98])),last(75,.5,np.array([-.98]))))
# D
X,WX=np.polynomial.legendre.leggauss(200);X=(X+1)/2;WX=WX/2
nr={k:[sp.lambdify((y,b,bp),e) for e in r] for k,r in RULE.items()}
for d in json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','functionals.json')))['functionals']:
    t,s0=d['T'],d['s0'];C=np.array(d['coefficients']);ch=np.polynomial.chebyshev.chebval;ph=np.array([(1-X)**2*ch(2*X-1,c) for c in C]);p0=np.array([ch(-1.,c) for c in C])
    dp0=np.array([-2*ch(-1.,c)+2*ch(-1.,np.polynomial.chebyshev.chebder(c)) for c in C])
    def low(Y,B,Bp,lg):
        q2=t*X*X;o=0
        for i,k in enumerate(nr):
            P,c,gg=(f(Y,B,Bp) for f in nr[k]);o+=((P/(1+q2)+c-gg*q2)*X*ph[i]*WX).sum()+(1-Y*Y)/4/t*(((ph[i]-p0[i])/X*WX).sum()+p0[i]*(lg+.5*np.log(t)+np.euler_gamma-np.log(2)))
        return o-s0*B*B/96*(X*ph[6]*WX).sum()
    f=lambda Y,B:low(Y,B,0.,140.);a=f(0,0);c1=(f(0,1)-f(0,-1))/2;c2=(f(0,1)+f(0,-1))/2-a;a1=(f(1,0)-f(-1,0))/2;a2=(f(1,0)+f(-1,0))/2-a;e=f(1,1)-a-c1-c2-a1-a2
    best=(a+a1*Yall+a2*Yall**2-(c1+e*Yall)**2/(4*c2)).max();s2=lambda P:0
    print("D. s0=%d T=%d: largest low-energy value %.4f (log 140); coefficient of beta_-^2 %.3f; residual beta_+ slope %.0e; sum phi_h(0)=%.3f; at y=+-1: %.3f %.3f; -phi_h'(0):"%(s0,t,best,c2,low(0,0,1,140)-a,p0[:6].sum(),*(a+a1*Y+a2-(c1+e*Y)**2/(4*c2) for Y in(1,-1))),np.round(-dp0,2))
    m3=(WX*X**3*ph[0]).sum()*t;print("   shift of g_00 that escapes: %.4f = %.0f%% of |g_00| on the line at beta_+=1; in units of the largest |g_00| terms 3/72: %.0f%%"%(best/m3,100*abs(best/m3)/(5/72),100*abs(best/m3)/(3/72)))
    for i,k in enumerate(nr): print("      %s: shift needed in slope g %.4f, or in constant c %.4f"%(k,best/((WX*X**3*ph[i]).sum()*t),-best/(WX*X*ph[i]).sum()))
