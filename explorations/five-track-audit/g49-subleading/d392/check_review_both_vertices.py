"""Checks for REVIEW-BOTH-VERTICES.md.  Claude (Opus 5.6), 1 January 2027.  One process, about a minute.
Free-field correlator engine: the definitions at the top of check_why_fail.py (run up to its tests).  Everything below is new.
Test: change how the picture changers on the dilaton are averaged in the closed-open-open region, by an arbitrary function of the
position u on the strip, redo EVERY entry, and see whether the one-dilaton sum moves.  S densities are per du, in thesis S units."""
import os
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'): os.environ[v]='1'
import time, math, re, numpy as np
T0=time.time(); here=os.path.dirname(os.path.abspath(__file__))
src=open(os.path.join(here,'check_why_fail.py')).read(); src=src[:src.index('\ndef ok(')]; exec(src)
pi=math.pi; r2=np.sqrt(2)
def ok(n,a,b,tol):
    print('[%5.1fs] %-74s %9.4f  against %9.4f'%(time.time()-T0,n,np.real(a),b),flush=True); assert abs(a-b)<tol,(n,a,b)
# ---- 0. arithmetic of the rule and of the thesis's own ledger, pairs (coefficient of L, coefficient of pi)
from fractions import Fraction as F
a0=F(-1,32); C1=lambda N:F(3,256)-F((N-4)*(N-5),64)                       # (1.97)
a1=(C1(7)-C1(0)-a0*F(7*6,2))/7; assert a1==F(1,8)                           # (1.11)
# (2.34): N legs give K[A^(N-2) sum A2 + N A^(N-1) S]; (2.39): K A^-2=-1/256 ; (2.57) with sqrt2 pi A2 in (2.55): A=-2/pi => K/A=1/(128 pi)
A=-2/pi; assert abs((-1/256*A**2)/A-1/(128*pi))<1e-15
rule=lambda c,S:(F(c,2)+S[1],S[0])                                         # 128 a1 = first + second * L/pi
add=lambda d:tuple(sum(v[i] for v in d.values()) for i in (0,1))
th=dict(kappa=(2,-1),Y=(2,2),phi=(-10,-1),theta=(0,16)); assert add(th)==(-6,16) and rule(2,add(th))==(17,-6)   # = 17/128 - 3L/(64 pi)
li=dict(Rwall=(16,-8),kappa=(2,-1),Y=(2,0),phi=(-20,4),theta=(0,20)); lf=dict(Rwall=(24,-8),kappa=(3,-1),Y=(3,-1),phi=(-30,10),theta=(0,16))
assert rule(2,add(li))==(16,0)==rule(0,add(lf))
nw={k:v for k,v in li.items() if k!='Rwall'}; print('our l ledger with only the wall removed: 128 a1 = %s + (%s) L/pi; the thesis has 17 - 6 L/pi'%rule(2,add(nw))); assert rule(2,add(nw))==(24,-16)
# pole term: keep everywhere / drop everywhere (c and the l_p p piece of theta) / drop only in theta
print('128 a1, l vertex: poles kept %s, dropped in both places %s, dropped only in theta %s ; (A.27) has no such pole: 16'%(1+15,0+19,1+19))
# constant in Y: (2.151) at the boundary values (2.131), |g| (orientation-preserving coordinates)
a=1/30.**2; al=30.; fn=lambda x,g2,g4:-2*math.log(abs(x-1))+math.log(abs(g2))+math.log(abs(g4))
s=lambda x:fn(x,1/al,al**-3); t=lambda x:fn(x,al**-3,al**-3); u_=lambda x:fn(x,1/al,al)
ok('(2.151) over the three intervals with positive radii (printed: -2 pi i)',s(-a)-u_(-al**2)+t(1-a)-s(a)+u_(al**2)-t(1+a),0,2e-5)
# l_k part of the theta amplitude, theta p-slash l_k-slash lambda(k): momentum conservation gives -2, as for a dtau leg in (2.38)
p,k,lp,lk=kin(3.); lam=nullb(k)[0]; ok('sum over legs of pslash l_kslash on lambda(k) = -2',abs(-(up(k)@lo(lk)@lam)+2*lam).max(),0,1e-10)
# ---- 1. weights.  D = rotation-symmetric coordinate about the puncture; w = strip coordinate through the two open punctures
def ew(z0,b1,b2): return 1-z0*(1/(z0-b1)+1/(z0-b2))                         # 1+ew*D on a |D| ring = circle flat in w
def wf(z0,b1,b2,D,f):                                                       # displacement of the changer by f along the strip (image by -f)
    z=z0*(1+D)/(1-D); r=(z-b1)/(z-b2)/((z0-b1)/(z0-b2)); dw=-1j*np.log(r); wp=-1j*(1/(z-b1)-1/(z-b2))*2*z0/(1-D)**2
    return (f if z0.imag>0 else -f)*D*wp/dw**2
def W0(z0,b1,b2,D,m): return 1+ew(z0,b1,b2)*D if m in('w','f') else 1+0*D     # m='D': reference
def pairw(m,z1,D1,z2,D2,b1,b2):
    """weight of the two closed changers in choice m: 'D','w', or 'f' = first-order response to a common displacement (base 'w')"""
    if m!='f': return W0(z1,b1,b2,D1,m)*W0(z2,b1,b2,D2,m)
    return wf(z1,b1,b2,D1,1.)*W0(z2,b1,b2,D2,'w')+W0(z1,b1,b2,D1,'w')*wf(z2,b1,b2,D2,1.)
def one(m,z0,D,b1,b2): return wf(z0,b1,b2,D,1.) if m=='f' else W0(z0,b1,b2,D,m)
ring=lambda s,d:s*1j*(1+d)/(1-d)
def kappa(u,fr,m,N=10):
    be=np.tan(u/2); Wo=lambda:[(1.,vec(q=-2,x=1,g=2),vec(x=1),None)]
    V=VD(np.zeros(10),None) if fr else [[E(vp(a),IS),E(vm(a),-1.)] for a in(1,2,3,5)]+[[E(vm(a),IS),E(vp(a),-1.)] for a in(1,2,3,5)]
    T=Tab([[bop(),Wo(),Wo(),XX(p),XX(q)]+v for p in 'Fcb' for q in 'Fcb' for v in V]); e=np.exp(2j*pi*(np.arange(N)+.37)/N); d1=.1*e[:,None,None]; d2=.1*e[None,:,None]
    WW=pairw(m,1j,d1,-1j,d2,be,-be); s=2*be/(1+be*be); d=.25*min(be,1)*e[None,None,:]; r=0
    for z0,v in ((-be,-1.),(be,1.)): r=r+(T.ev([z0+d,-be,be,ring(1,d1),ring(-1,d2),1j,-1j])*(v+s*d)*d*WW).mean()
    return (r/(2/(1+be*be))*r2/1j).real/8
def Ywall(u,fr,m,side=1,al=30.,lt=5.,N=10,h=1e-5):
    """Y walls; the vertex region keeps the 'D' ring, the closed-open-open region uses m; the jump on the closed puncture is included"""
    be=np.tan(u/2); P,a=maps(be,al,lt); Pp,_=maps(be*(1+h),al,lt); Pm,_=maps(be*(1-h),al,lt)
    vel=[((Pp[i][0]-Pm[i][0])/(2*h*be),(math.log(abs(Pp[i][1]))-math.log(abs(Pm[i][1])))/(2*h*be)) for i in range(3)]
    V=VD(np.zeros(10),None) if fr else [[E(vp(a),IS),E(vm(a),-1.)] for a in range(1,5)]+[[E(vm(a),IS),E(vp(a),-1.)] for a in range(1,5)]
    e=np.exp(2j*pi*(np.arange(N)+.37)/N); sh=lambda ax:e.reshape([-1 if i==ax else 1 for i in range(4)]); s1=side; b=(be,-be); tot=0
    pp=[('F','F'),('c','b'),('b','c'),('b','F'),('F','b'),('b','b'),('c','c'),('c','F'),('F','c')]
    T1=Tab([[xi_(),bop(),Y_(),K2_,Y_(),XX(p),XX(q)]+v for p,q in pp for v in V]); T2=Tab([[xi_(),bop(),Y_(),K2_,XX(p)]+v for p in 'Fcb' for v in V]); ref=0. if m=='f' else 1.
    for r in range(3):
        ii=(r,(r+1)%3,(r+2)%3); z=[P[i][0] for i in ii]; v=[vel[i] for i in ii]; dm=min(abs(z[0]-z[1]),abs(z[1]-z[2]),abs(z[0]-z[2])); rb=.12*min(dm,1); rx=.03*min(dm,1)
        def B_(T,x,sl,idx,w):
            t=0
            for q in idx:
                d=rb*sh(3); t=t+(T.ev([x if isinstance(c,str) and c=='xi' else (z[q]+d if isinstance(c,str) else c) for c in sl])*(v[q][0]+v[q][1]*d)*d*w).mean()
            return t
        d0,d1,d2,d3=.1*sh(0),.1*sh(1),.1*sh(2),.06*sh(2)
        f1=lambda x:B_(T1,x,['xi','b',z[0],z[1],z[2],ring(1,d0),ring(-1,d1),1j,-1j],(0,1,2),pairw(m,1j,d0,-1j,d1,*b)) if T1.g else 0
        f2=lambda x,kk,w:B_(T2,x,['xi','b',z[0],z[1],kk,1j,-1j],(0,1),w) if T2.g else 0
        K,O=ring(s1,d0),ring(-s1,d2); wk=one(m,s1*1j,d0,*b)
        g2=(f2(z[0]+rx*sh(2),K,1.)-f2(O,K,1.))*ref                          # open -> closed, 'D' rings
        g2=g2+f2(ring(s1,d3),ring(-s1,d1),ref-one(m,s1*1j,d3,*b))              # kept changer: 'D' -> m
        g2=g2+f2(O,K,wk-pairw(m,s1*1j,d0,-s1*1j,d2,*b))                        # the other one: 'D' -> m
        tot=tot+f1(z[2]+rx*sh(2))-f1(a)-g2
    return (1j*r2*2*tot/(2/(1+be*be))).real/4
def phichange(u,fr,m,y=1e-4,N=10):
    """change of the ten-phi entry (trace of the map), reference 'D' -> m, from the wall |x|>1/L; partner leg: an axion"""
    X=np.tan(u); ph=np.exp(2j*pi*(np.arange(N)+.37)/N); c=[]
    for tv in (vm(2),vm(1)):
        Q=Phi(3.,tv,fr); r=0
        for s in (1,-1):
            a,g=.2*ph[:,None],.13*ph[None,:]; A,C=ring(s,a),ring(-s,g); ev=lambda b,q:Q.W.ev([b,q,X,1j,-1j,1j*y,-1j*y],Q.mom(y)); ref=0. if m=='f' else 1.
            wa=one(m,s*1j,a,X,0.); r=r+(ev(A,C)*(ref-wa)).mean()+(ev(C,A)*(wa-pairw(m,s*1j,a,-s*1j,g,X,0.))).mean()
        c.append((r/2).imag*(1+X*X))
    U2=-c[1]/dot(Q.lp,Q.k).real; return -(10*c[0]-2*U2)/(2*r2)               # total = bulk - wall; 4 sqrt2 L <-> -2L; trace 10, or 10-2 for e_mu nu
def thetachange(u,fr,m,y=1e-4,N=10):
    """change of the sixteen-theta entry: one changer on the dilaton (side-averaged), the other on the Ramond strip"""
    X=np.tan(u); ph=np.exp(2j*pi*(np.arange(N)+.37)/N); T=Theta(3.,0,0,fr); T.build(); o=[]
    b=np.sqrt(min(abs(X),1)*y)*np.exp(2j*pi*(np.arange(16)+.37)/16)[None,:]; ref=0. if m=='f' else 1.
    for kd in 'NR':
        for s in (1,-1): a=.2*ph[:,None]; o.append((T.W[kd].ev([ring(s,a),b,X,1j,-1j,1j*y,-1j*y],T.mom(y))*(ref-one(m,s*1j,a,X,0.))).mean())
    return -4*pi*(np.mean(o)*(1+X*X)/(2j*pi)).real                            # total = bulk + wall here (section 3); h/(pi/2)=1 <-> 8 pi
# Ramond wall: the neck form of check_why_fail.py with general ring map A(u), and with a displacement weight
i0=src.index('def form('); i1=src.index('# ---- ghost gauge-volume walls'); q=src[i0:i1].replace('def form(u,free,Bs,p,hand','def form2(u,free,Bs,p,hand,fk,fm')
q=q.replace("ax(mz,1))]; w=ax(bw,0)*bsg; i=3","ax(mz,1))]; w=ax(bw,0)*bsg*WT(sg,ax); i=3").replace("x0=2.2+11.3j;","zz=zeta(.1*dm)\n    def WT(sg,ax): return ax(fk/zz,2) if fk else (ax(fm/zz,1) if sg>0 else 0.)\n    x0=2.2+11.3j;")
assert 'WT(sg,ax)' in q; exec(q)
PP=[1.1+25j,1.1+2*pi/2+25j]
def rwall(u,fr,m,A=None):
    ct=1/np.tan(u); flat=lambda u:1e-9
    if m=='f': g=[-np.mean([form2(u,fr,B,P,'R',*w,A=flat) for P in PP]).real for B in 'Lu' for w in ((1.,None),(None,1.))]; return (g[0]+g[1])*2*ct+g[2]+g[3]
    g,kk=[-np.mean([form(u,fr,B,P,'R',A=A or (flat if m=='w' else (lambda u:.5/np.tan(u)))) for P in PP]).real for B in 'Lu']; return 2*ct*g+kk
# ---- 2. the test
for u in (.7,1.9):
    ct=1/np.tan(u); print('--- u = %.1f'%u)
    ok('R wall, (A.27), any ring map A(u): 10cot^2+4+4A cot, here A=.3+.2(v-u)',rwall(u,1,'',lambda v:.3+.2*(v-u)),10*ct**2+4+1.2*ct,1e-3)
    for side in (1,-1): ok('Y density (A.27), reference ring, changer side %+d'%side,Ywall(u,1,'D',side),1.5/np.sin(u)**2-1,.02)
    for fr,nm in ((1,'(A.27)'),(0,'l vertex')):
        for m,lab in (('w','circle flat in D -> flat in strip'),('f','common displacement f(u), per f')):
            d=[rwall(u,fr,m),kappa(u,fr,m),Ywall(u,fr,m),0.,0.]
            if m=='w': d=[x-y for x,y in zip(d,(rwall(u,fr,'D'),kappa(u,fr,'D'),Ywall(u,fr,'D'),0,0))]
            d[3]=phichange(u,fr,m); d[4]=thetachange(u,fr,m)
            w=dict(R=d[0],kappa=d[1],Y=d[2],phi=d[3],theta=d[4]); c2=ct*ct
            if m=='w': exp=[-2*c2,-c2/4,-c2/4,2.5*c2,0] if fr else [0]*5
            else: exp=[-16*ct-2*ct/3-10*ct**3,-(137/24)*ct-1.25*ct**3,-(17/24)*ct-1.25*ct**3,(85/12)*ct+12.5*ct**3,16*ct] if fr else [-16*ct-8*ct**3,-5*ct-ct**3,-ct-ct**3,6*ct+10*ct**3,16*ct]
            print('  ',nm,lab,{a:round(float(b),3) for a,b in w.items()})
            assert all(abs(x-y)<.02+.006*abs(y) for x,y in zip(d,exp)),exp
            ok('   SUM of all five changes',sum(d),0,.06); 
            if m=='f' or fr: print('      without the Ramond wall: %.3f'%(sum(d)-d[0])); assert abs(sum(d)-d[0])>.2
# totals for (A.27) with the strip-flat circle: int cot^2=(2,-1), int du=(0,1)
J=np.array([2,-1.]); I=np.array([0,1.]); w=dict(R=10*J+4*I,kappa=np.array([3,-1])-J/4,Y=np.array([3,-1])-J/4,phi=np.array([-30,10])+2.5*J,theta=16*I)
print('(A.27), strip-flat circle:',{a:'%+gL%+gpi'%tuple(b) for a,b in w.items()},'S =',sum(w.values())); assert np.allclose(w['R'],[20,-6]) and np.allclose(sum(w.values()),[0,16])
# which overall scales of the five entries does the test fix?  rows: coefficients of cot^2, cot^3 and cot asserted above
import sympy as sp
Q=sp.Rational; M=sp.Matrix([[-2,-Q(1,4),-Q(1,4),Q(5,2),0],[-Q(50,3),-Q(137,24),-Q(17,24),Q(85,12),16],[-8,-1,-1,10,0],[-16,-5,-1,6,16]]); R_,Y__,t_=sp.symbols('R Y t')
sol=sp.solve(list(M*sp.Matrix([R_,1,Y__,1,t_])),[R_,Y__,t_]); print('scales, given the kappa and phi entries:',sol); assert sol=={R_:1,Y__:1,t_:1}
# ---- 3. sign of the theta wall: bulk difference of two changer positions = + d/dy (wall difference), so total = bulk + wall
T=Theta(3.,0,0,1); T.build(); sh=lambda z:np.array([[[[z]]]]); b1,b2,a_=sh(.7+.9j),sh(-.8-1.3j),sh(.2+2.1j); y=.3; h=1e-4
Bk=lambda b:T.bulkx('N',np.array([y]),1,a=a_,b=b,nx=30)[0]; Wl=lambda b,q:T.wallx('N',np.array([q]),1,b*q/y,a=a_,nx=30)[0]; D=Bk(b1)-Bk(b2); R=((Wl(b1,y+h)-Wl(b2,y+h))-(Wl(b1,y-h)-Wl(b2,y-h)))/2/h
ok('theta sector: bulk difference / (d/dy wall difference)',D/R,1,1e-3)
print('all checks passed in %.0f s'%(time.time()-T0))
