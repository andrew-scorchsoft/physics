"""Runs the original numerical checks. See regge-audit/ for the symbolic checks. About a minute. Needs numpy, scipy and sympy. Units: graviton mass m=1."""
import os
for v in("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"): os.environ.setdefault(v,"2")
import time,itertools,numpy as np,sympy as sp;from scipy.integrate import quad;from scipy.optimize import brentq;from scipy.special import j0,jv
import amplitudes as A,functional as F,regge,notebook_sign,control
t0=time.time();ok=[]
def say(name,good,*a): ok.append(bool(good));print("PASS" if good else "FAIL",name,*a,"[%.0fs]"%(time.time()-t0),flush=True)
R=sp.Rational;y,b,bp,T,l,v,w,pA,pB=sp.symbols('y beta_- beta_+ T l v w p_A p_B');Q=(1-y**2)/4
# (residue of 1/(1-t), constant, coefficient of -t) for a_2; massless pole Q/(-t) in all of them
RULE={'00':((y+b)**2/4,R(7,18)-5*b**2/18-bp/9,(3+3*b**2+2*y*b-8*bp)/72),
      '10':((y+b)*(2*y+b)/8,R(1,3)-b**2/16-y*b/24-bp/12,(4+b**2-4*bp)/96),
      '11':((2*y+b)**2/16,R(1,4)-b**2/12-bp/16,b**2/64),
      '20':(y*(y+b)/2,(1-b*y)/6,0),'21':(y*(2*y+b)/4,0,0),'22':(y**2,0,0)}
print("1. Sum rules against the tree amplitudes (contour integrals), 6 random points, |t| up to 60")
rng=np.random.default_rng(5);HEL={'00':(0,0,0,0),'10':(1,0,1,0),'11':(1,1,1,1),'20':(2,0,2,0),'21':(2,1,2,1),'22':(2,2,2,2)};f={h:sp.lambdify((y,b,bp),r) for h,r in RULE.items()};d2=d3=0
for _ in range(6):
    x=rng.uniform(.05,.95);b2,b3=rng.uniform(-1,1,2);b1=1-2*b2-b3;t=-10**rng.uniform(-.5,1.78);a=A.arcs(t,x,b2,b3,list(HEL.values()),Ns=(2,3),R=300.,n=16)
    for i,h in enumerate(HEL): P,c,g=f[h](2*x-1,b1-b3,b1+b3);d2=max(d2,abs(a[i,0]-(P/(1-t)+x*(1-x)/(-t)+c+g*t)));d3=max(d3,abs(a[i,1]-(-(b1-b3)**2/96 if h=='11' else 0)))
say("a_2 and a_3 rules",d2<1e-7 and d3<1e-8,"worst difference %.0e, %.0e"%(d2,d3))
print("2. Growth at beta_1=beta_3")
g=max(abs(A.arcs(t,x,q,1-2*q-(1-2*q)/2,Ns=(3,4,5,6),R=120.,n=16)).max() for x,q,t in((.5,.25,-.8),(.3,-.4,-7.)));say("no helicity class grows faster than s^2",g<1e-10,len(A.REP),"classes, largest s^3..s^6 coefficient %.0e"%g)
g=abs(A.arcs(-7.,.3,.3,.1,Ns=(4,5,6),R=120.,n=16)).max();say("nothing faster than s^3 when beta_1 is not beta_3",g<1e-10,"%.0e"%g)
print("3. Exact crossing: M(ab->ab) at s<0 from the rotated physical u-channel amplitudes")
w3=0
for u,t,x,b2,b3 in((200.,-20.,.5,.25,.25),(37.,-9.,.3,.1,.4)):
    s=4-t-u;allh=list(itertools.product(F.m,repeat=4));Mu=A.amps([u],t,x,b2,b3,allh)[0:,0].reshape(25,25);chi=np.arcsin(2*np.sqrt(-t)/np.sqrt((u+t)*(u-4)));Dp,Dm=F.d2(np.array([chi]))[0],F.d2(np.array([-chi]))[0]
    for a_,b_ in((0,0),(1,0),(1,1),(1,-1),(2,0),(2,1),(2,-1),(2,2)):
        V,W=[np.outer(D[:,2-a_],D[:,2+b_]).ravel() for D in(Dp,Dm)];L=A.amps(np.array([s+0j]),t,x,b2,b3,[(a_,b_,a_,b_)])[0,0];w3=max(w3,abs(V@Mu@W-L)/abs(L))
say("eight elastic helicities at two points",w3<1e-7,"worst relative difference %.0e"%w3)
r=control.heavy_control();say("control: a heavy spin-2 state put in by hand, seven elastic helicities",r['error']<1e-9 and r['least_eigenvalue']>-1e-12,"worst relative difference %.0e, spectral matrix positive to %.0e"%(r['error'],-r['least_eigenvalue']))
print("4. The closed-form certificate (leading order in |t|/s0)")
Af=lambda u:2/np.pi*(np.arccos(u)-u*np.sqrt(1-u*u));Bf=lambda u:2/np.pi*(np.arccos(u)-u*np.sqrt(1-u*u)*(3-2*u*u));I=lambda h,**k:quad(h,0,1,limit=300,**k)[0]
e=max(max(abs(I(lambda u:u*Af(u)*j0(2*z*u))-.5*(jv(1,z)/z)**2),abs(I(lambda u:u*Bf(u)*j0(2*z*u))-(jv(2,z)/z)**2)) for z in(.3,1.,2.5,5.,9.));say("transforms are the squares",e<1e-9,"%.0e"%e)
mo=[I(lambda u:u*Af(u)),I(lambda u:u**3*Af(u)),I(lambda u:u*Bf(u)),I(lambda u:u**3*Bf(u)),I(lambda u:(Af(u)-1)/u)+np.log(2),I(lambda u:(Bf(u)-1)/u)+np.log(2)];say("moments 1/8, 1/32, 0, -1/64, -1/2, -5/4",np.allclose(mo,[1/8,1/32,0,-1/64,-1/2,-5/4],atol=1e-8))
part=lambda h,m1,m3,p,k:RULE[h][0]*p+RULE[h][1]*m1*T-RULE[h][2]*m3*T**2+Q*(l-k)
S=sp.expand(part('10',R(1,8),R(1,32),pA,R(1,2))+w*part('00',0,-R(1,64),pB,R(5,4))+v*part('11',R(1,8),R(1,32),pA,R(1,2)));ws=sp.solve(sp.diff(S,bp),w)[0];S=sp.expand(S.subs(w,ws))
say("w that cancels beta_+",sp.simplify(ws-(R(3,4)-(6+R(9,2)*v)/T))==0,"w =",sp.simplify(ws))
S0=sp.expand(S.subs({b:0,v:0}));cl=-5*T**2/6144+29*T/768+Q*((R(7,4)-6/T)*l-R(1,2)-R(5,4)*(R(3,4)-6/T))+y**2/4*(pA+(R(3,4)-6/T)*pB);say("formula on beta_1=beta_3",sp.simplify(S0-cl)==0)
say("T^2 part for v=1/2 is -(5-2y b+b^2/2)T^2/6144",sp.simplify(S.subs(v,R(1,2)).coeff(T,2)+(5-2*y*b+b**2/2)/6144)==0)
Sf=sp.lambdify((b,y,T,l,v,pA,pB),S);pole=lambda f_,T_:T_*I(lambda u:u*f_(u)/(1+T_*u*u))
def big(T_,log,vv,ys):
    """largest S over beta_-, at each y: exact, because S is a quadratic"""
    a=(T_,log+.5*np.log(T_)+np.euler_gamma-2*np.log(2),vv,pole(Af,T_),pole(Bf,T_));s0,sp_,sm=(Sf(k,ys,*a) for k in(0.,1.,-1.));qa,qb=(sp_+sm)/2-s0,(sp_-sm)/2
    return np.where(qa<0,s0-qb**2/(4*np.minimum(qa,-1e-300)),1e6).max()
line=[brentq(lambda T_:Sf(0.,2*x-1,T_,log+.5*np.log(T_)+np.euler_gamma-2*np.log(2),0.,pole(Af,T_),pole(Bf,T_)),15,1e4) for log,x in((0,1.),(75,.99),(75,.5),(140,.5))]
al=[brentq(lambda T_:min(big(T_,log,.5,ys),1e6),15,3e4) for log,ys in((0,np.array([1.])),(75,np.array([.98])),(75,np.linspace(-1,1,2001)),(140,np.linspace(-1,1,2001)))]
say("beta_1=beta_3: fails above |t| =",[round(z) for z in line]==[54,74,225,298],"%.1f (x=1), %.1f (x=.99, log 75), %.1f (x=.5, log 75), %.1f (x=.5, log 140)"%tuple(line))
say("every coupling: fails above |t| =",[round(z) for z in al]==[84,104,262,344],"%.1f (x=1), %.1f (x=.99, log 75), %.1f (all x, log 75), %.1f (all x, log 140)"%tuple(al))
print("5. The finite-s0 functionals, exact kinematics and crossing. Six values of s and a coarse J grid here; functional.py is the fine check")
for T_,s0,yy in F.load():
    mn=min((*F.least(F.Block(s0*k,T_,s0,dense=.4),yy),k) for k in(1.,1.02,1.1,1.5,3.5,25.));w140,w75=F.worst(yy,T_,s0,140.),F.worst(yy,T_,s0,75.);U,W=F.nodes(260);B=F.basis(U);g0=5/72*(B@(W*U**3))@yy[:F.K]*T_
    phi0=sum(F.AT0@yy[h*F.K:h*F.K+F.K] for h in range(6))
    say("s0=%g (E=%.0f m), |t|<=%g"%(s0,s0**.5,T_),mn[0]>0 and w140[0]<0 and w75[0]<0 and phi0>0,"least eigenvalue %.1e at J=%d, s/s0=%g; largest action %.4f (log 140), %.4f (log 75); extra growth needed %.0f%%"%(*mn,w140[0],w75[0],100*w140[0]/g0))
print("6. arXiv:2311.00022")
r=regge.leftover();say("minimal coupling plus real <=2-derivative contact terms: no growth beyond s^2",r['after']<1e-11 and r['imaginary']<1e-11,"largest coefficient %.1f before, %.0e after"%(r['before'],r['after']))
c1,c2=notebook_sign.basis_test(7.3,-1.9,1),notebook_sign.basis_test(7.3,-1.9,-1);say("notebook's structures as coded, then with the sign corrected",c1['rank']==197 and c2['rank']==97 and c1['missed']==27 and c2['missed']==0,"rank %d then %d; contact candidates missed %d then %d of %d"%(c1['rank'],c2['rank'],c1['missed'],c2['missed'],c2['of']))
print("7. Logs. hbar c = 1.973e-7 eV m, L = c/H0 = 1.37e26 m (H0 = 67.4 km/s/Mpc)");L=299792.458/67.4*3.0857e22
for n,m in(("1 eV",1.),("1 TeV",1e12),("100 TeV",1e14),("reduced Planck mass",2.435e27)): print("   ln(mL) for m = %s: %.0f"%(n,np.log(m*L/1.973e-7)))
print("ALL PASS" if all(ok) else "SOMETHING FAILED",len(ok),"checks, %.0fs"%(time.time()-t0))
