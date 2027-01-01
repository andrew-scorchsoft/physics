"""Checks for AXION-TWO-WAYS.md.  Claude (Opus 5.6), 1 January 2027.  One process, one BLAS thread, about a minute.  NUMERICAL checks, not proofs.
Reuses the correlator engine and the neck of check_axion_row.py (A).  New: the whole ledger of the (-3/2,-1/2) axion with its one changer kept
at the holomorphic puncture (D+) or at the antiholomorphic one (D-), undisplaced, with kappa^1 exchange; BRST tests of both forms; spurious poles.
Overall constants: the prefactors of each row come from the dilaton rows (l vertex, (A.27)) and are re-checked on them here."""
import os, sys
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'): os.environ[v]='1'
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); sys.dont_write_bytecode=True
import check_axion_row as A
from check_axion_row import *
Lx,Rx=('C','L'),('C','R'); one=lambda z:1+0*z; corr0=A.corr; p_=P0; mom0=[(P0,1j,-1j)]; out=sys.stdout
def ok(n,a,b,tol):
    a=complex(a); b=complex(b); print('[%4.0fs] %-88s %9.4f%+9.4fi | %9.4f%+8.4fi'%(time.time()-T0,n,a.real,a.imag,b.real,b.imag),flush=True); assert abs(a-b)<tol,(n,a,b)
# ---- 1. closure.  Y = c dxi e^-2phi ; <X(P2) [X(keep) V] phi(0) Y(w)> may not depend on P2, w
print('1. BRST tests, null p, C = (1/2) l-slash p-slash')
def ctrl(): C=.5*Kv(L0)@lo(L0+.3*em(1)+P0); return [[R3(I16[a]),S(C[a]/math.sqrt(32))] for a in range(16) if abs(C[a]).max()>1e-12]
def moved(V,keep,parts='Fcb'):
    o=[]; r=ring(keep,.15*eN(12))
    for v in (em(0),ep(0),em(1),ep(1)):
        T=Tab([[PC(a),PC(c)]+u+[E(v),YY(g=1)] for a in 'Fcb' for c in parts for u in V])
        if T.g: o.append([T.ev([P2,r,1j,-1j,0.,w],mom0).mean() for P2,w in ((.7+.9j,2.1),(.2-1.9j,2.1),(-1.3+.6j,-1.4),(3+.1j,.6))])
    o=np.array(o); return abs(o).max(),abs(o-o[:,:1]).max()
def pole(V,keep):
    d=.15*eN(16); o=[0]
    for v in (em(0),ep(0),em(1),ep(1)):
        T=Tab([[PC(a)]+u+[E(v)] for a in 'Fcb' for u in V])
        if T.g: o+=[(T.ev([ring(keep,d),1j,-1j,0.],mom0)*d**k).mean() for k in (1,2)]
    return max(abs(np.array(o)))
def contour(V):
    o=[0]
    for v in (em(0),em(1)):
        for i in range(16):
            for j in range(16):
                T=Tab([[[(1.,XI,XI,None)],E(v),bstrip(S(I16[i])),[(1.,SPM[j]+(.5,0.,0.),None,None)],JG()]+u for u in V])
                if T.g:
                    for c0 in (1j,-1j): z,w=circ(c0,.3,20); o.append((T.ev([3.1,-2.3,.2,1.7,z,1j,-1j],mom0)*w).sum())
    return abs(np.array(o)).max()
VL=pairs(Lx,P0,L0); ok('(-3/2,-1/2): contour of eta e^phi G',contour(VL),0,1e-10)
for k,nm in ((1,'D+ (-1/2,-1/2)'),(-1,'D- (-3/2,+1/2)')): ok(nm+': pole of the changer at its puncture (p-slash p-slash)',pole(VL,k),0,1e-10); ok('   spread when another changer and Y move',moved(VL,k)[1],0,1e-10)
c=moved(VL,-1,'F')[1]; print('       D- without its ghost term eta e^{3phi/2}: spread %.1f, NOT closed'%c); assert c>1
c=pole(ctrl(),-1),moved(ctrl(),-1)[1],contour(ctrl()); print('       control, C pslash not 0: pole %.2f, spread %.1f, contour %.3f: fails as it should'%c); assert min(c)>.01
# ---- 2. coupling to kappa^1 and phi
print('2. discs with one open string (upper: changer at +i, then at -i)')
def dsc(kind,P,op): return Tab([[PC(q),op]+v for q in 'Fcb' for v in pairs(kind,P0,L0)]).ev([P,0.,1j,-1j],mom0).mean()
k1=[(1.,vec(q=-2,x=1,g=2),XI,None)]; K={}
for kind,want in (('l',(-2*r2,2*r2)),('D',(-2*r2,2*r2)),(Lx,(0,4*r2)),(Rx,(-4*r2,0))):
    for s,w in zip((1,-1),want): K[kind,s]=dsc(kind,ring(s,.2*eN(12)),k1); ok('<%s, kappa^1>, changer at %+di'%(kind,s),K[kind,s],w,1e-6); ok('   <.., phi>',dsc(kind,ring(s,.2*eN(12)),E(em(0))),2,1e-9)
# ---- 3. two-point functions: constant and l.k terms (c in 128 a1 = c/2 + S/pi), kappa^1 exchange = K K'/2
print('3. two-point disc, r + 2 I2 (log term removed), then with kappa^1 exchange')
def Vx(kind,p,l): return DIL() if kind=='D' else DIL(l,p) if kind=='l' else AXC(p,l,kind[1],(1. if kind[1]=='L' else -1.)/math.sqrt(32))
def two(sv,k1_,k2_,cs,y0s=(1/400.,1/3200.),N=8):
    p,k,lp,lk=kin(sv); V1=Vx(k1_,p,lp); V2=Vx(k2_,k,lk); B=Bvel(V2,1j,-1j)
    T=Tab([[PC(q[0]),PC(q[1])]+a+b for q in q9 for a in V1 for b in B]); D=Tab([[PC(q),[(1.,XI,XI,None)]]+a+b for q in 'Fcb' for a in V1 for b in V2]); res=[]
    for s1,s2 in cs:
        r=[]
        for y0 in y0s:
            Y,W=grid_y(y0,7); Y=Y[:,None,None]; rr=.2*(1-Y)/(1+Y); e=em8(N)[None,:,None]; P1=s1*1j*(1+rr*e)/(1-rr*e); g=lambda y:y*s2*1j*(1+.2*(1-y)/(1+y)*em8(N,.11))/(1-.2*(1-y)/(1+y)*em8(N,.11))
            P2=g(Y); h=1e-5; dP=(g(Y+h)-g(Y-h))/2/h; z=[P1,P2,1j,-1j,1j*Y,-1j*Y]; m=[(p,1j,-1j),(k,1j*Y,-1j*Y)]; f=T.ev(z,m)
            if D.g: f=f+dP*D.ev(z,m)
            r.append((f.mean((1,2))*((1-Y[:,0,0])/(1+Y[:,0,0]))**sv*W).sum()+2*I2(sv,y0))
        res.append(r[1]+(r[1]-r[0])/7)
    return res,dot(lp,k).real+dot(lk,p).real
C2={}
for a,b,cs in ((Lx,Lx,((1,1),(-1,-1),(-1,1))),(Lx,'D',((1,1),(-1,1),(-1,-1))),('l','l',((1,1),))):
    r,lk_=two(6.,a,b,cs)
    for (s1,s2),x in zip(cs,r):
        t=x+K[a,s1]*K[b,s2]/2; print('       %s%+d %s%+d bulk %.3f'%(a,s1,b,s2,x.real)); ok('   with kappa^1'+(' (l vertex control: -2(l.k+l.p))' if a=='l' else ': no constant, no l term, so c = 0'),t,-2*lk_ if a=='l' else 0,.03)
# ---- 4. theta: whole disc <axion, theta, dilatino>, ghost-completed dilatino, second changer on the dilatino
print('4. theta entry from the disc.  T = -I2 + c1 + c2 lp-slash p-slash;  16 pi (c1+c2) is the entry')
M0=16*r2*2j*pi; AXC0=A.AXC
def disc(half,chs,L=60.,nc=2,sv=6.):
    p,k,lp,lk=kin(sv); lam=null(k)@np.array([1.,-.3,.5,.2,.7,-.4,.1,.6]); B=np.array([lam,up(lp)@lo(p)@lam]).T; i0=int(np.argmax(abs(lam))) if nc==1 else int(np.argmax(abs(B[:,1]-B[:,0]))); I=[i0]+([max(range(16),key=lambda i:abs(np.linalg.det(B[[i0,i]])))] if nc==2 else [])
    v=[TH2(sv,half,'gh',i,'L').tot(L**-2.,onax(chs,.3),onax(chs,.3),8,8)/-M0 for i in I]; r=np.linalg.solve(B[I],v) if nc==2 else [v[0]/lam[i0],0]; return r[0]+I2(sv,L**-2.),r[1]
A.AXC=lambda p,l,side='L',n=1.:[[[(math.sqrt(32)*t[0],)+t[1:] for t in a],b] for a,b in DIL()]
d=[disc(0,s,60.,1)[0] for s in (1,-1)]; A.AXC=AXC0; kx=(d[1]-d[0])/2
ok('kappa^1 exchange needed by the dilaton (A.27), changer at +i (half 0)',kx,1,.02); ok('   dilaton (A.27): c1 with exchange, known 1/2',d[0]+kx,.5,.02)
TH_={}
for half in (0,1):
    c1,c2=disc(half,-1); q=(1 if half==0 else -1)*K[Lx,-1]/K['D',1]*kx.real
    print('       half %d, D-: bulk c1 %.4f, kappa^1 %+.3f, c2 %.4f'%(half,c1.real,q.real,c2.real)); ok('   D-: c1+c2 with exchange',c1+q+c2,1.25,.02); TH_[half]=16*(c1+q+c2).real
ok('   D+ (same code, one component): c1, c2=0',disc(0,1,60.,1)[0],.5,.01)
# ---- 5. rows that live on the closed-open-open wall, density per du
print('5. densities per du')
def rw(u,kind,keep,nu):
    ct=1/math.tan(u); av=lambda B:-np.mean([neck(u,kind,B,nu,P,one,None,hand=keep) for P in PP]); return -2*r2*(2*ct*av('L')+av('u'))
def ph(u,kind,keep,N=12):
    X=math.tan(u); e=eN(N); V=pairs(kind,P0,L0,True); T=Tab([[xi_(),PC(q),bstrip(E(ep(a) if s>0 else em(a))),dc(E(em(a) if s>0 else ep(a)))]+v for q in 'Fcb' for a in range(5) for s in (1,-1) for v in V])
    ev=lambda b:T.ev([b,ring(keep,.13*e[None,:]),X,0.,1j,-1j]).mean(); return -1j/r2*(ev(X+.3*min(abs(X),1)*e[:,None])-ev(ring(-keep,.2*e[:,None])))*(1+X*X)
def yy(u,kind,keep,al=30.,lt=5.,N=8,h=1e-5):
    be=math.tan(u/2); P,a=maps(be,al,lt); Pp,_=maps(be*(1+h),al,lt); Pm,_=maps(be*(1-h),al,lt); tot=0; V=pairs(kind,P0,L0,True)
    vel=[((Pp[i][0]-Pm[i][0])/(2*h*be),(math.log(abs(Pp[i][1]))-math.log(abs(Pm[i][1])))/(2*h*be)) for i in range(3)]; sh=lambda ax:eN(N).reshape([-1 if i==ax else 1 for i in range(4)]); bop=[(sb,BB,None,None)]; K2=[(1.,vec(x=-1,g=2),None,None)]
    T1=Tab([[xi_(),bop,YY(),K2,YY(),PC(q[0]),PC(q[1])]+v for q in q9 for v in V]); T2=Tab([[xi_(),bop,YY(),K2,PC(q)]+v for q in 'Fcb' for v in V])
    for r in range(3):
        ii=(r,(r+1)%3,(r+2)%3); z=[P[i][0] for i in ii]; v=[vel[i] for i in ii]; dm=min(abs(z[0]-z[1]),abs(z[1]-z[2]),abs(z[0]-z[2])); rb=.12*min(dm,1); rx=.03*min(dm,1); d0,d1,d2=.1*sh(0),.1*sh(1),sh(2)
        def B_(T,x,sl,idx):
            if not T.g: return 0
            return sum((T.ev([x if isinstance(c,str) and c=='xi' else (z[q]+rb*sh(3) if isinstance(c,str) else c) for c in sl])*(v[q][0]+v[q][1]*rb*sh(3))*rb*sh(3)).mean() for q in idx)
        f1=lambda x:B_(T1,x,['xi','b',z[0],z[1],z[2],ring(1,d0),ring(-1,d1),1j,-1j],(0,1,2)); f2=lambda x:B_(T2,x,['xi','b',z[0],z[1],ring(keep,d0),1j,-1j],(0,1)); tot+=f1(z[2]+rx*d2)-f1(a)-f2(z[0]+rx*d2)+f2(ring(-keep,.1*d2))
    return -1j*r2*2*tot/(2/(1+be*be))/4      # sign fixed by the l vertex; (A.27) then tests it
def thw(u,kind,s,N=20):
    """trace over theta of xi(s i): Ramond end carries the other changer.  [s=+1] - [s=-1] = theta entry (changer at -i) - (changer at +i)"""
    X=math.tan(u); e=eN(N); T=Tab([[xi_(),PC(q),bstrip(S(I16[i])),dc(R3(I16[i],pe(SPP[i]+(-.5,0.,0.),SPM[i]+(-1.5,0.,1.))[1]))]+v for q in 'Fcb' for i in range(16) for v in pairs(kind,P0,L0,True)])
    return -1j/r2*T.ev([ring(s,.2*e[:,None]),.4*min(abs(X),1)*e[None,:],X,0.,1j,-1j]).mean()*(1+X*X)
us=(.7,pi/3,1.9)
for u in us:
    c2=math.cos(u)**2; ct2=c2/math.sin(u)**2; cs2=1+ct2
    if u==us[0]:
        for kind,w in (('l',(8*ct2,4-10*cs2,cs2)),('D',(12*ct2+4,10-15*cs2,1.5*cs2-1))):
            ok('control %s, u=%.2f: Ramond wall'%(kind,u),sum(rw(u,kind,-1,n) for n in (2,1)),w[0]-(2*ct2 if kind=='D' else 0),2e-3); ok('   ten phi',ph(u,kind,-1),w[1],2e-3); ok('   Y',yy(u,kind,-1),w[2],.02)   # strip-flat ring in the neck: (A.27) gives 10cot^2+4
    for kind,good in ((Lx,1),(Rx,-1)):
        a=sum(abs(rw(u,kind,good,n)) for n in (2,1))+abs(ph(u,kind,good))+(abs(yy(u,kind,good)) if kind==Lx else 0); assert a<1e-4,a      # exact by charge count at zero ring size
        if kind==Lx or u==us[0]:
            r=[rw(u,kind,-good,n) for n in (2,1)]; h=math.cos(u/2)**4,math.sin(u/2)**4; nm='u=%.2f %s, '%(u,'(-3/2,-1/2) D-' if kind==Lx else '(-1/2,-3/2), changer at +i')
            ok(nm+'Ramond wall, nu=2: -16cos^4(u/2)',r[0],-16*h[0],1e-3); ok('   nu=1: -16sin^4(u/2)',r[1],-16*h[1],1e-3); ok('   ten phi and Y',abs(ph(u,kind,-good))+abs(yy(u,kind,-good)),0,.01)
            t=good*(thw(u,kind,1)-thw(u,kind,-1)); ok('   theta, D- minus D+, from the open wall: 8(1+cos^2 u); odd part dropped',t.real,8*(1+c2),1e-3); ok('   Ramond wall + theta at this u',sum(r)+t.real,0,2e-3)
            od=32*(h[0]*math.cos(u/2)**2-h[1]*math.sin(u/2)**2)/math.sin(u); ok('   the odd part, zero with symmetric cut-offs: +-32i(cos^6-sin^6)/sin u',t.imag*good,od,5e-3)
print('       all D+ entries of these rows vanish to 1e-4')
# first-order displacement of the changer kept at -i: theta against the Ramond wall
for u in (.7,1.9):
    ct=1/math.tan(u); dr=-2*r2*sum(2*ct*a+b for a,b in [[-np.mean([neck(u,Lx,B,n,P,lambda z:1/z,None,hand=-1) for P in PP]) for B in 'Lu'] for n in (2,1)])
    X=math.tan(u); e=eN(20); T=Tab([[xi_(),PC(q),bstrip(S(I16[i])),dc(R3(I16[i],pe(SPP[i]+(-.5,0.,0.),SPM[i]+(-1.5,0.,1.))[1]))]+v for q in 'Fcb' for i in range(16) for v in pairs(Lx,P0,L0,True)]); a=.2*e[:,None]
    dt=-1j/r2*(T.ev([ring(-1,a),.4*min(abs(X),1)*e[None,:],X,0.,1j,-1j])*(-wf(-1j,X,0.,a))).mean()*(1+X*X); print('       D- displaced, u=%.1f: theta %s'%(u,np.round(dt,3))); ok('   Ramond wall + theta (real part), per unit displacement',dr.real+dt.real,0,2e-3); assert abs(dt.real)>3
# phi wall with the partner leg emitting kappa^1 (its conjugate c eta sits at 0), component of phi along p
def J_(kind,keep,L,N=12):
    T=Tab([[xi_(),PC(q),bstrip(E(em(0))),HH()]+v for q in 'Fcb' for v in pairs(kind,P0,L0)]); e=eN(N); o=0; t,w=gauss(np.linspace(math.log(1/L),math.log(1e4),16),8)
    for sg in (1,-1):
        x=sg*np.exp(t); X=x[:,None,None]; K_=ring(keep,.13*e[None,None,:]); f=lambda b:T.ev([b,K_,X,0.,1j,-1j],mom0).mean((1,2)); o+=((f(X+.3*np.minimum(abs(X),1)*e[None,:,None])-f(ring(-keep,.2*e[None,:,None])))*w*np.exp(t)).sum()
    return o
jj=lambda kind: 2*(J_(kind,-1,80.)-J_(kind,1,80.))-(J_(kind,-1,40.)-J_(kind,1,40.))
ok('phi wall, partner emitting kappa^1: (D- minus D+) over the same for the dilaton = ratio of kappa^1 couplings',jj(Lx)/jj('D'),(K[Lx,-1]-K[Lx,1])/(K['D',-1]-K['D',1]),1e-3); ok('   its size, -4 pi i',jj(Lx),-4j*pi,.02)
# ---- 6. spurious poles of xi(P) on the strip
print('6. xi(P) round its poles, changer kept at -u: residue, then the two higher Laurent terms')
for nu,sh_ in ((1,0.),(2,pi)):
    for u in ((.9,1.4) if nu==1 else (1.4,1.9)):
        r=.2; e=np.exp(2j*pi*(np.arange(16)+.3)/16); ref=neck(u,Lx,'u',nu,.3+2.9j,one,None,hand=-1,N=8,NB=8); L_=lambda c:[((ref-np.array([neck(u,Lx,'u',nu,c+r*x,one,None,hand=-1,N=8,NB=8) for x in e]))*(r*e)**k).mean() for k in (1,2,3)]
        a=L_(2*u+sh_); print('       nu=%d u=%.1f  at P=2u%s: '%(nu,u,'+pi' if nu==2 else ''),np.round(a,4),' at +u:',np.round(abs(np.array(L_(u))).max(),6)); assert abs(a[0])>.05 and abs(a[1])+abs(a[2])<.02*abs(a[0])
# ---- 7. finite nome: sign of the odd spin structure, and the wall at u=1/L against kappa^1
print('7. annulus at nome .06'); A.corr=corrQ
nk=lambda u,kind,keep,nu,mv,p=2.: complex(neck(u,kind,'L',nu,p,one,mv,hand=keep,bim=2.2,x0=.3+.2j,N=8,NB=12)); r=[nk(.9,Lx,-1,nu,lambda z:1/z) for nu in (3,4,2,1)]
ok('3-4-2-1 with the changer kept at -i: nu=2 and 1 enter with one sign',r[0]-r[1]-r[2]-r[3],0,1e-8); assert abs(r[3])>.05
W={}
for kind in (Lx,'l'):
    a=[sum(s*nk(u,kind,-1,nu,None) for s,nu in ((1,3),(-1,4),(-1,2),(-1,1))) for u in (.016,.008,.004)]; e=[2*a[1]-a[0],2*a[2]-a[1]]; W[kind]=(4*e[1]-e[0])/3
ok('left wall, u -> 0: axion D- over l vertex = ratio of their kappa^1 couplings',W[Lx]/W['l'],K[Lx,-1]/K['l',-1],1e-3); A.corr=corr0
# ---- 8. ledger
x,w=gauss([0,pi],20); Rw=-(8*(1+np.cos(x)**2)*w).sum()/pi; print('8. in units of pi:  D+ : 0, 0, 0, 0, 8, sum 8    D- : Ramond wall %.3f (nu=2: -6, nu=1: -6), 0, 0, 0, theta %.2f'%(Rw,np.mean(list(TH_.values()))))
ok('D- sum / pi',Rw+np.mean(list(TH_.values())),8,.3); n,w=gauss([0,pi],6); ti=sum(a*(thw(u,Lx,1)-thw(u,Lx,-1)).real for u,a in zip(n,w))/pi; ok('open-wall integral: theta D- minus D+, in pi (12 = 20 - 8, without the disc of section 4)',ti,12,.01); ok('   D- sum / pi with that',Rw+8+ti,8,.01)
print('all checks passed in %.0f s'%(time.time()-T0))
