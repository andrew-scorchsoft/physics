"""Ordered four-fermion disks (all -1/2 picture, no PCO).
String side: for every weight assignment the correlator is ONE monomial  N x^{n_s}(1-x)^{n_t} (n in {-1,0,1}),
regulated to N x^{s+n_s}(1-x)^{t+n_t} with formal null 6D momenta (T-dual D5/D9).  Pole residues: s: N if n_s=-1, t: N if n_t=-1.
Field side: tree exchange of chi,a,w,wbar built from cubic couplings c.  Components (n_s,n_t)=(-1,-1) require T_s=T_t."""
import itertools, sys, numpy as np
from cubic import *
from scipy.special import beta, ellipk
from scipy.integrate import quad
sd=su=1
def fields(sd,su):
    F_=[('l',ad,A) for ad in(1,2) for A in range(1,5)]+[('t',al,A) for al in(1,2) for A in range(1,5)]+[('m',0,A) for A in range(1,5)]+[('b',0,A) for A in range(1,5)]
    return F_
B_=[('x',a) for a in range(6)]+[('a',m) for m in range(4)]+[('w',1),('w',2),('v',1),('v',2)]   # v=wbar_{ad}(lower)
def vert(c,sd,su):
    """V[(b,i,j)]: S3 = Tr b psi_i psi_j (natural colour order, boson first), from the SWY-form action, C=1"""
    V={}
    def ad_(b,i,j,v):
        if abs(v)>1e-12: V.setdefault((i,j),{}); V[(i,j)][b]=V[(i,j)].get(b,0)+v
    for A in range(1,5):
        for ad in(1,2):
            o,cf=raise_dot(ad,sd)
            ad_(('w',ad),('l',o,A),('b',0,A),-c['1']*cf); ad_(('v',ad),('m',0,A),('l',o,A),c['2']*cf)
            for al in(1,2):
                for m in range(4):
                    ad_(('a',m),('l',o,A),('t',al,A),-c['a']*sg[m,al-1,ad-1]*cf); ad_(('a',m),('t',al,A),('l',o,A),-c['a']*sg[m,al-1,ad-1]*cf)
        for B in range(1,5):
            for a in range(6):
                for ad in(1,2):
                    o,cf=raise_dot(ad,sd); ad_(('x',a),('l',ad,A),('l',o,B),-2*c['ll']*Sib[a,A-1,B-1]*cf)
                    o,cf=lower_und(ad,su); ad_(('x',a),('t',ad,A),('t',o,B),-2*c['tt']*Sig[a,A-1,B-1]*cf)
                ad_(('x',a),('b',0,A),('m',0,B),c['m']*Sig[a,A-1,B-1])
    return V
def Kinv(sd):
    K={}
    for a in range(6): K[(('x',a),('x',a))]=1/8.
    for m in range(4): K[(('a',m),('a',m))]=1/2.
    for ad in(1,2):          # h wbar^{ad}w_{ad} = h cf wbar_o w_ad
        o,cf=raise_dot(ad,sd); K[(('v',o),('w',ad))]=K[(('w',ad),('v',o))]=1/cf
    return K
def op(f,yb=1):
    k,a,A=f
    return {'l':lambda:Vlam(a,A),'t':lambda:Vth(a,A),'m':lambda:Vmu(A,-yb),'b':lambda:Vmu(A,yb)}[k]()
PROC=['llll','tttt','lltt','ltlt','lttl','llbm','bmbm']
def exch(V,K,i,j,k,l):
    a=V.get((i,j),{}); b=V.get((k,l),{})
    return sum(x*K.get((p,q),0)*y for p,x in a.items() for q,y in b.items())
def test(c,sd=1,su=1,procs=PROC,verbose=True):
    V=vert(c,sd,su); K=Kinv(sd); FL=fields(sd,su); res={}
    for pr in procs:
        both=bad=sel=selbad=0; ratios=set()
        for t in itertools.product(*[[f for f in FL if f[0]==ch] for ch in pr]):
            L=[op(f) for f in t]
            if add(*L)!=(0,0,0,0,0,-2,0): continue
            ns=dot(L[0],L[1]); nt=dot(L[1],L[2])
            # y-direction only counts massless DD exchange; bmbm t-channel is D3-D3 (open 33 scalars), not testable here
            Ts=-exch(V,K,t[0],t[1],t[2],t[3]); Tt=+exch(V,K,t[1],t[2],t[3],t[0])
            sel+=1
            if (abs(Ts)>1e-9)!=(ns==-1): selbad+=1
            if pr!='bmbm' and (abs(Tt)>1e-9)!=(nt==-1): selbad+=1
            if ns==-1 and nt==-1 and pr!='bmbm':
                both+=1; ratios.add(complex(np.round(Ts/Tt,6)))
                bad+=abs(Ts-Tt)>1e-9
        res[pr]=(sel,selbad,both,bad,ratios)
        if verbose: print("   %s: components %4d, selection-rule failures %d, double-pole comps %3d, residue mismatches %3d, T_s/T_t = %s"%(pr,sel,selbad,both,bad,sorted(ratios,key=str)))
    return res
E4=np.exp(.25j*np.pi)
DER={'ll':-1,'tt':1,'a':1,'m':2,'1':1j,'2':1j}         # derived, one representative (uniform-Billo raising sd=su=+1); C=1
SWY={'ll':-1,'tt':-1,'a':-1,'m':-2j,'1':1j,'2':1j}
if __name__=="__main__":
    def inv(c): return c['ll']*c['tt']/c['a']**2, c['ll']*c['m']/(c['1']*c['2'])
    print("DERIVED (sd=su=+1), I1,I2 =",inv(DER)); test(DER)
    print("PRINTED (4.11), raising sd=su=+1, I1,I2=",inv(SWY)); test(SWY)
    print("PRINTED (4.11), uniform raising psi^I=eps^{IJ}psi_J for both chiralities (sd=-1,su=+1)"); test(SWY,sd=-1)
    print("--- negative controls: single changes of the derived set; number of double-pole mismatches [lltt+ltlt.., llbm]")
    for k in COUP:
        for nm,f in (('x(-1)',-1),('x i',1j),('x sqrt2',2**.5)):
            c=dict(DER); c[k]=c[k]*f; r=test(c,verbose=False)
            print("   ",k,nm,{p:"%d/%d"%(r[p][3],r[p][2]) for p in PROC if r[p][2]})
    print("printed with only c_m -> +-2:", {s:test(dict(SWY,m=2*s),sd=-1,verbose=False)['llbm'][3] for s in(1,-1)})
    print("--- regulated integrals B(s+n_s+1,t+n_t+1) minus poles, s=t=1e-3 : ")
    s=t=1e-3
    print("  double pole:",beta(s,t)-1/s-1/t,"  single pole:",beta(s,t+1)-1/s,"  none:",beta(s+1,t+1),
          " (contact constant for single-pole comps -> 0; 'none' comps have field-theory residue 0)")
