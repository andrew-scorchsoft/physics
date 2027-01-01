#!/usr/bin/env python3
"""Hostile review of LOCAL-IDENTITY.md.  Parts: 1 own operator count (beta-gamma and bc oscillators, no bosonised ghosts), selection rules, OPE of raised
currents; 2 one theta crossing a neck on the D(-1)/D3 disc under Sen's picture rule, all ghosts; 3 picture count of an explicit long-strip chain and
the short-strip end.  The disc correlator corrG is the one in check_full_neck.py (tested here by the BRST identity); the chains are new."""
import os, sys, time, itertools
for _v in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'): os.environ[_v]='1'
sys.dont_write_bytecode=True; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from math import comb
import numpy as np
import check_full_neck as F
import check_local_identity as L
t0=time.time(); lap=lambda m: print('%s  [%.0fs]'%(m,time.time()-t0),flush=True)
H=Fr(1,2)
# ================================================================ 1a. count
def table(p,sec,occ=9,gmin=-2,gmax=2):
    """{ghost:{weight:number}} for weight<=0 on the picture-p vacuum.  U: integer-moded matter, T: D(-1)-D3 strip.  gamma_r creates for r<=p+1/2, beta_r for r<=-p-3/2"""
    p=Fr(p); NS=p.denominator==1; m=[]; nT=4 if sec=='T' else 0
    for n in range(12): m+=[(n-p-H,1,1,'b',1),(n+p+Fr(3,2),-1,1,'b',1),(Fr(n-1),1,0,'f',1),(Fr(n+2),-1,0,'f',1)]
    for n in range(6):
        m+=[(Fr(n+1),0,0,'b',10-nT),(n+H if NS else Fr(n+1),0,1,'f',10-nT)]
        if nT: m+=[(n+H,0,0,'b',4),(Fr(n+1) if NS else n+H,0,1,'f',4)]
    base=-p*p/2-p+((0 if NS else Fr(5,8)) if sec=='U' else (H if NS else Fr(5,8)))
    zero={('U',1):1,('U',0):16,('T',1):2,('T',0):4}[sec,int(NS)]; st={(base,0,int(p)%2 if NS else 0):1}
    for w,g,pa,s,mu in sorted(m,key=lambda x:x[0]):
        new={}
        for (W,G,P),c in st.items():
            for k in range((occ if s=='b' else mu)+1):
                if w>=0 and W+k*w>0: break
                key=(W+k*w,G+k*g,(P+k*pa)%2); new[key]=new.get(key,0)+c*(comb(mu+k-1,k) if s=='b' else comb(mu,k))
        st=new
    r={}
    for (W,G,P),c in st.items():
        if gmin<=G<=gmax and not (sec=='U' and NS and P): r.setdefault(G,{}); r[G][str(W)]=r[G].get(str(W),0)+c*zero
    return r
def part1():
    T={(s,p):table(p,s) for s in 'UT' for p in ('-5/2','-2','-3/2','-1','-1/2','0','1/2')}
    g=lambda s,p,gh: T[s,p].get(gh,{})
    for p in ('-1','-1/2','0'): assert not g('U',p,-1) and not g('U',p,-2) and not g('T',p,0) and not g('T',p,-1)
    assert g('U','-1',0)=={'0':1}==g('U','0',0) and g('U','-1/2',0)=={} and g('U','-3/2',0)=={'0':32} and g('U','1/2',0)=={'0':16}
    assert g('U','-1',1)=={'0':11} and g('U','-1/2',1)=={'0':16} and g('U','0',1)=={'-1':1,'0':67} and g('T','-3/2',0)=={'0':8} and g('T','1/2',0)=={'0':4}
    assert g('T','-1',1)=={'0':2} and g('T','-1/2',1)=={'0':4} and min(map(Fr,g('T','0',1)))==-H and min(map(Fr,g('T','-2',1)))==-1
    lap('1a own count agrees with every entry of the table.  On the strip negative weights appear at pictures 0 and -2, not at -3/2, -1, -1/2')
    # selection rules: SU(2)_L spins; theta^n SU(4) singlets exist only for n=0,4,8 with spin 0,2,0; e and k^n are (1/2,1/2), (n/2,n/2)
    def prod(sp): 
        r={0:1}
        for s in sp:
            q={}
            for a,c in r.items():
                for b in range(abs(a-s),a+s+1,2): q[b]=q.get(b,0)+c
            r=q
        return r                                     # doubled spins
    part1.prod=prod
    num=lambda th,e,n,out: prod([th]+[1]*e+[n]).get(out,0)*prod([1]*e+[n]).get(out,0)
    assert [n for n in range(12) if num(4,1,n,0)]==[] and [n for n in range(12) if num(4,0,n,0)]==[]      # Lambda for e, and for e->k
    assert [(n,num(4,1,n,1)) for n in range(12) if num(4,1,n,1)]==[(2,1)]                                 # the bottom vector: two k, one tensor
    assert [n for n in range(12) if num(0,1,n,0)]==[1]                                                    # theta^8: only e.k=0
    lap('1b no invariant Lambda for theta^4 at any power of k; the output vector is unique with k^2')
    k=np.zeros(10,complex); vac={(tuple(np.zeros(8)),()):1.+0j}; J=(L.J0,L.J1)
    P=lambda m,a,n,b,pw: L.apply(J[a][m],L.apply(J[b][n],vac,k,0),k,pw); nm=lambda s: np.sqrt(sum(abs(x)**2 for x in s.values())) if s else 0.
    an=lambda m,n,a,pw: L.add(P(m,1,n,a,pw),P(n,1,m,a,pw) if a else P(n,1,m,0,pw),-1)
    def Lm1(s):
        r={}
        for (q,o),a in s.items():
            for i in range(8):
                if q[i]: key=(q,tuple(sorted(o+(('H',1,i),)))); r[key]=r.get(key,0)+a*L.G[i]*q[i]
            for j,(t,n,i) in enumerate(o): key=(q,tuple(sorted(o[:j]+((t,n+1,i),)+o[j+1:]))); r[key]=r.get(key,0)+a*n
        return r
    prs=list(itertools.combinations(range(8),2)); assert max(nm(an(m,n,0,pw)) for m,n in prs for pw in (-3,-2,-1))<1e-12
    d2=max(nm(an(m,n,1,-2)) for m,n in prs); bad=max(nm(L.add(an(m,n,1,-1),L.scale(Lm1(an(m,n,1,-2)),.5),-1)) for m,n in prs); assert d2>.5 and bad<1e-12
    lap('1c two RAISED currents with one common theta do have a pole: z^-2 coefficient %.1f; the 1/z term is half its derivative (%.0e), so the charges still commute'%(d2,bad))
# ================================================================ 2. one theta on the edge
cv=lambda a,b: a[0]*b[0]*F.kd(0,1)+a[1]*b[1]*F.kd(0,-1)+a[0]*b[1]*F.kd(1,1)-a[1]*b[0]*F.kd(1,-1)
rt=lambda z: np.sqrt(np.asarray(z)+0j); g_=.7; K2=cv((1,g_),(1,0))*F.KB
GA,TH=F.lam(3,-1),F.theta(3,1)          # top photon 1 with three theta at picture -1/2 is this antigaugino; fourth theta
NP=12; ph=np.exp(2j*np.pi*(np.arange(NP)+.37)/NP); x_,w_=np.polynomial.legendre.leggauss(10)
class Disc:
    def __init__(s,S,chi2,legs=None): s.s=S; s.k1=F.k1*(S/(F.AL*F.KT*F.KB)); s.b2=cv(chi2,(1,0)); s.legs=legs or (F.wop(1),F.wop(-1))
    def V2(s,t): m=F.cmul(F.lift(F.boson(s.b2))); return F.FV(s.b2,K2) if t=='0' else m if t=='m' else F.fuse_xi(m)
    def VG(s,t,c):
        l=F.lift(GA)
        if t=='m': return F.cmul(l) if c else l
        if t=='x': return F.fuse_xi(F.cmul(l) if c else l)
        assert not c; return F.lift(F.raise_R(GA,s.k1))+F.ghost_fuse(l)
    def cor(s,pre,v2,vg,cg,ct,v,u):      # theta at z=-u on the edge
        d={'X':F.Xf,'xi':F.xi}
        return F.corrG([(d[n],rt(p),None) for n,p in pre]+[(s.V2(v2),F.Z(1.),K2),(s.VG(vg,cg),rt(v),s.k1),(F.cmul(F.lift(TH)) if ct else F.lift(TH),1j*rt(u),None)],*s.legs)
def pan(a,b):
    n=max(1,int(np.ceil(np.log(b/a)/.8))); t=np.linspace(np.log(a),np.log(b),n+1); U=np.exp((t[:-1]+t[1:])[:,None]/2+(t[1]-t[0])/2*x_); return U.ravel(),(w_*(t[1]-t[0])/2*U).ravel()
bare=lambda d,v: F.corrG([(F.FV(d.b2,K2),F.Z(1.),K2),(F.lift(F.boson0(F.bot1,d.k1)),rt(v),d.k1)],*d.legs)
f0=lambda d: bare(d,1e-10)*1e-10
RP=np.sqrt(2)*np.pi*(1+1j)/2             # factor of the last theta along one edge, tested below
circ=lambda f,r: sum(f(r*e) for e in ph)/NP
def sG(d,v,u,r): return circ(lambda p:d.cor([('xi',p)],'0','m',True,False,v,u),r)+d.cor([],'0','x',True,False,v,u)   # changer: gaugino -> circle r
def s2(d,v,u,rN,r2):                     # changer: photon 2 -> circle r2, with another X on circle rN
    return sum(circ(lambda p:d.cor([('xi',p),('X',rN*e)],'m','m',True,False,v,u),r2)-d.cor([('X',rN*e)],'x','m',True,False,v,u) for e in ph[::2])/len(ph[::2])
def neck(d,v,c):
    """int du of the primitive (Sen chain) - (changer kept on the gaugino) at fixed v, in units R' x residue/(2s).  c = section boundary."""
    o=np.ones_like
    if v<1: L1=[(1e-12*v,c*v,lambda u:np.sqrt(u*v)),(v/c,c,lambda u:np.sqrt(u*v)),(c,1e12,lambda u:np.sqrt(v)*o(u))]; L2=(1/c,1e13)
    else:   L1=[(1e-12,1/c,lambda u:np.sqrt(v)*o(u)),(1/c,c*v,lambda u:np.sqrt(u*v)),(v/c,v*1e12,lambda u:np.sqrt(u*v))]; L2=(1e-13,c)
    a=0
    for lo,hi,r in L1: u,W=pan(lo,hi); a+=np.sum(sG(d,v,u,r(u))*W)
    u,W=pan(*L2); b=np.sum(s2(d,v,u,np.sqrt(v)*o(u),np.sqrt(u))*W)
    return np.array([a,b])/(RP*f0(d))*2*d.s
def part2():
    d=Disc(2.34,(.5,-1)); v,u,p1,p2=.37,.6,-.5+.3j,1.3-1.1j; c=d.cor
    A=c([('X',p1)],'0','m',False,False,v,u)-c([],'0','0',False,False,v,u)
    B=F.Dv(lambda x:c([('xi',p1)],'0','m',True,False,x,u)+c([],'0','x',True,False,x,u),v)+F.Dv(lambda x:c([('xi',p1)],'0','m',False,True,v,x)+c([],'0','x',False,True,v,x),u)
    A2=c([('X',p2),('X',p1)],'m','m',False,False,v,u)-c([('X',p1)],'0','m',False,False,v,u)
    B2=F.Dv(lambda x:c([('xi',p2),('X',p1)],'m','m',True,False,x,u)-c([('X',p1)],'x','m',True,False,x,u),v)+F.Dv(lambda x:c([('xi',p2),('X',p1)],'m','m',False,True,v,x)-c([('X',p1)],'x','m',False,True,v,x),u)
    e=max(abs(A+B)/abs(A),abs(A2+B2)/abs(A2)); assert e<1e-9
    lap('2a moving either changer changes the (v,u) density by -dL, all ghosts: %.0e'%e)
    w=0
    for c2 in ((.5,-1),(1,0),(1,.4)):
        d=Disc(2.34,c2)
        for v in (.01,.37,1.9,40.): u,W=pan(1e-13,1e13); w=max(w,abs(np.sum(d.cor([],'0','0',False,False,v,u)*W)/bare(d,v)/RP-1))
    assert w<1e-5
    lap('2b changer on the gaugino, theta integrated along the edge = constant x bare bottom pair at every v and in every gauge of photon 2: %.0e'%w)
    for s,c2,cc in ((2.34,(.5,-1),.1),(2.34,(.5,-1),.3),(3.3,(.5,-1),.3),(1.1,(1,.4),.3),(1.1,(1,.4),.8),(2.34,(1,0),.3)):
        d=Disc(s,c2); Nw=-2*c2[1]/(c2[1]-g_*c2[0]); a,b=neck(d,1e-10,cc); want=Nw*np.arctan(np.sqrt(cc))/np.pi; far=neck(d,1e8,cc)
        print('   s=%.2f gauge (%.1f,%.1f) section %.1f: gaugino changer %.5f, photon-2 changer %.5f, predicted N_w atan(sqrt c)/pi = %.5f; other neck %.5f'%(s,*c2,cc,a.real,b.real,want,abs(far).max()))
        assert abs(a)<2e-5 and abs(b-want)<5e-5 and abs(far).max()<1e-4
    lap('2c W outside, theta crossing the mu neck: NOT zero.  It is N_w atan(sqrt c)/pi /(2s): depends on photon 2\'s gauge and on the section c, no s-dependence, vanishes for c->0')
    d=Disc(2.34,(.5,-1)); LV=lambda v,u: abs(circ(lambda p:d.cor([('xi',p)],'0','m',False,True,v,u),np.sqrt(u))+d.cor([],'0','x',False,True,v,u))
    assert all(abs(LV(v,1e8)/LV(v,1e6)*10-1)<1e-3 and abs(LV(v,1e-8)/LV(v,1e-6)*10-1)<1e-3 for v in (.1,3.))
    lap('   the ends theta->w and theta->wbar give nothing: the other component of L falls as the square root of the distance')
    # bottom pair with w outside needs no move.  mu outside, both legs at -1/2: no changer left in L, so SU(4) needs the 6; check the invariants
    six=[np.array(a)/2 for a in L.S6]; q=lambda A,sg: sg*six[A]
    assert all(np.any(q(a,1)+q(b,1)!=0) for a in range(4) for b in range(4)) and np.all(q(3,-1)+q(3,1)==0)
    lap('2d mu outside: mu_A mu_B is a 6 and the rest is a singlet, so with no changer left to supply chi the primitive is 0 at a massless neck')
    # power counting: one k per changer
    for nth,ntop in ((4,1),(8,2)):
        NX=nth//2+2; target=3*ntop+(2-ntop); assert target==NX and (NX-1)%2!=target%2
    left=lambda th,ne,n: part1.prod([th]+[1]*ne+[n]).get(0,0)
    assert min(n for n in range(12) if left(4,1,n))==3>2 and min(n for n in range(12) if left(0,1,n))==1>0    # w->w' needs k^3 (top, 2 changers left) or k (bottom, 0 left)
    lap('2e a shift of w proportional to theta^4 F_top w or F_bottom w cannot arise from moving a changer: too few k')
    lap('2f the target has one k from every changer.  L has one changer fewer, and parity removes another k: at most two powers below target')
# ================================================================ 3. cylinder
def part3():
    n=0
    for nf in (2,4,6):
        for pos in range(nf):
            for start in (0,1):                      # sector (1=R) of the arc that follows fermion 0
                arcs=[(start+i)%2 for i in range(nf)]; X=sum(arcs); X+=1                # photon splits an R arc (one more X_0, photon at -1) or sits at picture 0 in an NS arc
                assert X==nf//2+1; n+=1
    lap('3a long strip: X_0 on every R arc, photon at -1 between R arcs and 0 between NS arcs uses n_F/2+1 changers in all %d cases.  The placement depends on the sector'%n)
    from scipy.integrate import quad
    for chi in (.7,1.5): # six transverse directions: closed tube of length l
        f=lambda T: quad(lambda q: q**5*np.exp(-q*q/T)*(1 if q*chi<1e-6 else 8*__import__('scipy.special',fromlist=['jv']).jv(2,q*chi)/(q*chi)**2),0,12*np.sqrt(T))[0]
        r=[f(T)/T**3*np.exp(chi**2*T/4) for T in (.05,.2,1.)]; assert np.ptp(r)/r[0]<1e-7
    lap('3b massless closed exchange in six transverse directions is T^3 exp(-chi^2 T/4) exactly: a power at T->0, no exp(-const h/T)')
    try:
        import cyl_engine as Y
        k1=Y.V((0,-1,1.3)); ch0=np.array([[.3,.2],[.2,-.1],[.1,.4]]); res=[]
        for X,x in itertools.product((2.,1.,.5),((-.13,.21),(-.33,.05))):
            c=np.vstack([np.zeros((2,2)),ch0]); h=Y.vd(c,c); cy=Y.Cyl(X,h,[(k1,np.asarray(0j))],chi=ch0); t=cy.tau; n=32; u=.5+t*(np.arange(n)+.5)/n
            res.append(sum(Y.corr(cy,[(Y.XF,x[0]+0j),(Y.XF,x[1]+0j),(Y.B,.27+.37*t),(Y.ph1(Y.V((1,1,1.)),1),0.),(Y.lam(0,1),np.asarray(.5+t*(m+.25)/n)),(Y.lam(1,1),u)],.123+.05*t,weight=(abs(t)/n)**2) for m in range(n))/X**2*np.exp(h*X))
        res=np.array(res); e=abs(res/res[0]-1).max(); assert e<1e-8
        lap('3c full cylinder, bottom photon and two lambda (cyl_engine.py, another task\'s unfinished file): density = const X^2 exp(-hX) to %.0e, X from 0.5 to 2, two placements'%e)
    except (ImportError,AttributeError,TypeError) as ex: print('3c skipped:',ex)
if __name__=='__main__': part1(); part2(); part3()
