#!/usr/bin/env python3
"""D390 LOCAL-IDENTITY: four theta round a top photon = constant x bottom photon, as an operator statement.

Part A is a Fock-space engine (modes of lattice vertex operators with oscillators, every ghost term of SWY (A.28)).  It acts with charges on
states, so no correlator, surface or other insertion enters.  It shares only the cocycle scheme with check_full_neck.py.
Part B lists every operator of weight <= 0 in the small Hilbert space.  Part C counts SO(10) invariants of theta^m.
Part D uses the check_full_neck.py engine to test a formula for the neck wall, including its dependence on the other photon's gauge."""
import os, sys, time
for _v in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'): os.environ[_v]='1'
import itertools, numpy as np
from collections import defaultdict
from fractions import Fraction as Fr
# ================================================================ A. Fock engine
AL=2.0
G=np.array([1,1,1,1,1,-1,1,1.])          # H1..H5, phi, sigma (c=+1), chi (xi=+1)
E=np.eye(8); PH,C,XI=E[5],E[6],E[7]
M8=np.zeros((8,8)); M8[1,0]=M8[2,:2]=M8[3,:3]=M8[4,:4]=1; M8[5,:5]=(1,-1,1,-1,1); M8[6,5]=2; M8[7,5]=2; M8[7,6]=1
def eps(a,b): return np.exp(1j*np.pi*(np.asarray(a)@M8@np.asarray(b)))
dot=lambda a,b: float(np.sum(G*np.asarray(a)*np.asarray(b)))
# state: dict {(q tuple, osc tuple)}: osc entries ('H',n,i) or ('X',n,M)
def clean(s,t=1e-12): return {k:v for k,v in s.items() if abs(v)>t}
def add(a,b,c=1.):
    r=defaultdict(complex,a)
    for k,v in b.items(): r[k]+=c*v
    return clean(r)
def scale(a,c): return {k:c*v for k,v in a.items()}
def weight(q,osc): 
    h=sum(x*x for x in q[:5])/2-q[5]**2/2-q[5]+q[6]**2/2-1.5*q[6]+q[7]**2/2-.5*q[7]
    return h+sum(o[1] for o in osc)
def apply(ops,st,k,power):
    """coefficient of z^power of the field sum(ops) acting on st (momentum k).  op=(coef,p,Xinsertions,dvec)"""
    out=defaultdict(complex)
    for (q,osc),amp in st.items():
        qa=np.array(q)
        for c,p,ins,d in ops:
            base=amp*c*eps(p,qa); e0=dot(p,qa); new=tuple(qa+p)
            # annihilation exponent: a^i_{-n} -> a^i_{-n} - p_i z^-n ; the d and X insertions contract too
            terms=[(1.,e0,())]                      # (coef,zpow,osc)
            lin=[]                                  # list of insertions to place
            # build polynomials: iterate over oscillators; each: keep, contract with exponent, or contract with an insertion
            insL=[('d',d)] if d is not None else []
            insL+=[('x',v) for v in ins]
            def rec(j,left,cf,zp,kept):
                if j==len(osc):
                    yield cf,zp,kept,left; return
                t,n,i=osc[j]
                yield from rec(j+1,left,cf,zp,kept+(osc[j],))
                if t=='H' and p[i]: yield from rec(j+1,left,-cf*p[i],zp-n,kept)
                for m,(tt,v) in enumerate(left):
                    if t=='H' and tt=='d' and v[i]: yield from rec(j+1,left[:m]+left[m+1:],cf*n*v[i],zp-n-1,kept)
                    if t=='X' and tt=='x' and v[i]!=0: yield from rec(j+1,left[:m]+left[m+1:],cf*n*v[i]*(-1j)*np.sqrt(AL/2),zp-n-1,kept)
            for cf,zp,kept,left in rec(0,insL,base,0.,()):
                # remaining insertions: zero mode or creation
                def place(l,cf,zp,kept):
                    if not l: yield cf,zp,kept; return
                    (tt,v),r=l[0],l[1:]
                    z0=dot(v,qa) if tt=='d' else -1j*AL*np.dot(v,k)
                    if z0!=0: yield from place(r,cf*z0,zp-1,kept)
                    nmax=int(round(power-(zp+e0)))+1+len(l)
                    for n in range(1,max(nmax,0)+1):
                        for i in range(8 if tt=='d' else 10):
                            vi=G[i]*v[i] if tt=='d' else v[i]
                            if vi!=0: yield from place(r,cf*vi*(1 if tt=='d' else -1j*np.sqrt(AL/2)),zp+n-1,kept+(('H' if tt=='d' else 'X',n,i),))
                for cf2,zp2,k2 in place(left,cf,zp,kept):
                    N=power-zp2-e0
                    if N<-1e-9: continue
                    N=int(round(N)); 
                    for cc,oo in schur(tuple(G*p),N):
                        out[new,tuple(sorted(k2+oo))]+=cf2*cc
    return clean(out)
_memo={}
def schur(gp,N):
    if (gp,N) in _memo: return _memo[gp,N]
    if N==0: r=[(1.,())]
    else:    # N S_N = sum_n (p.a_-n) S_{N-n}
        d=defaultdict(float)
        for n in range(1,N+1):
            for c,o in schur(gp,N-n):
                for i in range(8):
                    if gp[i]: d[tuple(sorted(o+(('H',n,i),)))]+=c*gp[i]/N
        r=[(c,o) for o,c in d.items() if abs(c)>1e-14]
    _memo[gp,N]=r; return r
# ---- fields
PX=-.5*1j*np.sqrt(2/AL)
def vec(i,s): v=np.zeros(10,complex); v[2*i]=1/np.sqrt(2); v[2*i+1]=-1j*s/np.sqrt(2); return v
PSI=[(i,s) for i in range(5) for s in (1,-1)]
unit=lambda i,s,ph: s*E[i]+ph*PH
DV=-2*XI+2*PH-C
def bif(*qs):        # product of exponentials ordered
    c=1.; acc=np.zeros(8)
    for q in reversed(qs): c*=eps(q,acc); acc=acc+q
    return c,acc
# b eta e^{2phi}: order e^{2phi} eta b as in (A.28)
cg,qg=bif(2*PH,-XI,-C); cc,qc=bif(C,XI)
def XPCO():
    return [(PX,unit(i,s,1),[vec(i,s)],None) for i,s in PSI]+[(cc,qc,[],XI),(-.25*cg,qg,[],DV)]
# spinors: theta index m: 0..3 -> alpha=++ , 4..7 -> alpha=-- ; SU(4) weights
S6=[(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]
def spin(a,b,A,sg,ph): return np.array([a/2,b/2]+[sg*x/2 for x in S6[A]]+[ph,0,0])
TH=[spin(a,a,A,1,-.5) for a in (1,-1) for A in range(4)]
# raised current: modes computed by X(z) fused on j.  J_{+1/2} = [Q,xi j] = lim X j (up to total derivative)
def fuse(ops1,q2,ins2=()):    # leading regular term of X(z) V_{q2}(0) for spin fields: z^0 coefficient without momentum: pieces
    out=[]
    for c,p,ins,d in ops1:
        e=dot(p,q2)
        if d is None and ins:
            if abs(e)<1e-9: out.append((c*eps(p,q2),p+q2,ins,None))
            else: assert e>0
        elif abs(dot(p-qg,p-qg))<1e-9:
            if abs(e-1)<1e-9: out.append((c*eps(p,q2)*dot(d,q2),p+q2,[],None))
            else: assert e>1,(e,q2)
    return out                # c d xi j term dropped: it is part of the total derivative d(c xi j)
J0=[[(1.,t,[],None)] for t in TH]
J1=[fuse(XPCO(),t) for t in TH]
def charge(m,r,st,k): return apply(J1[m] if r else J0[m],st,k,-1)
X0=lambda st,k: apply(XPCO(),st,k,0)
def comp2vec(pp,mm,pm,mp):   # vector with V.psi = sum
    return pp*np.conj(vec(0,1))+mm*np.conj(vec(0,-1))+pm*np.conj(vec(1,1))+mp*np.conj(vec(1,-1))
def bisp(l,t): return comp2vec(l[0]*t[0],l[1]*t[1],l[0]*t[1],-l[1]*t[0])
comp=lambda V,i,s: np.dot(vec(i,s),V)
def photon(e): # c e^{-phi} e.psi
    s=defaultdict(complex)
    for i,sg in PSI:
        x=comp(e,i,sg)
        if abs(x)>1e-13:
            c,q=bif(C,unit(i,sg,-1)); s[tuple(q),()]+=x*c
    return dict(s)
def readpol(st):
    v=np.zeros(10,complex); rest={}
    for (q,o),a in st.items():
        ok=False
        for i,sg in PSI:
            c,Q=bif(C,unit(i,sg,-1))
            if not o and np.allclose(Q,q): v=v+a/c*np.conj(vec(i,sg)); ok=True
        if not ok: rest[q,o]=a
    return v,rest
# ================================================================ B. operators of weight <= 0
# level counting in units of 1/8
def osc(bos,fer,N):
    """table[(level in halves, fermion parity)] for bosonic modes bos=[(first,mult)], fermionic fer; levels in units 1/2 up to N"""
    t={(0,0):1}
    def mul(t,l,stat):
        r={}
        for (n,p),c in t.items():
            k=0
            while n+k*l<=N and (stat=='b' or k<=1):
                key=(n+k*l,(p+(k if stat=='f' else 0))%2); r[key]=r.get(key,0)+c; k+=1
        return r
    for lst,stat in ((bos,'b'),(fer,'f')):
        for first,m in lst:
            for l in range(first,N+1,2):
                for _ in range(m): t=mul(t,l,stat)
    return t
NM=10
SEC={('U','NS'):(Fr(0),1,osc([(2,10),(2,1)],[(1,10)],NM)), ('U','R'):(Fr(5,8),16,osc([(2,10),(2,1)],[(2,10)],NM)),
     ('T','NS'):(Fr(1,2),2,osc([(1,4),(2,6),(2,1)],[(2,4),(1,6)],NM)), ('T','R'):(Fr(5,8),4,osc([(1,4),(2,6),(2,1)],[(1,4),(2,6)],NM))}
def ghosts():
    out={}
    for nc,nb,ne,nx in itertools.product(range(5),range(3),range(5),range(5)):
        R=lambda a,n: list(itertools.combinations(range(a,a+7),n))
        for c,b,e,x in itertools.product(R(-1,nc),R(2,nb),R(1,ne),R(1,nx)):
            w=sum(c)+sum(b)+sum(e)+sum(x)
            if w>8: continue
            key=(nc-nb+ne-nx,nx-ne,w); out.setdefault(key,[]).append((c,b,e,x))
    return out
GH=ghosts()
def dims(sec,p,gh,top=Fr(0)):
    s='NS' if Fr(p).denominator==1 else 'R'; h0,mult,tab=SEC[sec,s]; res={}
    for (g,ch,w),L in GH.items():
        if g!=gh: continue
        q=Fr(p)-ch; base=w-q*q/2-q+h0; room=top-base
        if room<0: continue
        assert room*2<=NM,(p,gh,room)
        for (n,par),c in tab.items():
            if Fr(n,2)>room: continue
            if s=='NS' and sec=='U' and (par+q)%2: continue
            # other sectors: one chirality of the zero modes per parity
            res[base+Fr(n,2)]=res.get(base+Fr(n,2),0)+c*mult*len(L)
    return {str(k):v for k,v in sorted(res.items())}
# ================================================================ C. SO(10) content of theta^m
W16=[s for s in itertools.product((1,-1),repeat=5) if s[0]*s[1]*s[2]*s[3]*s[4]>0]   # doubled weights
lam=[defaultdict(int) for _ in range(17)]; lam[0][(0,)*5]=1
for w in W16:
    for m in range(16,0,-1):
        for q,c in list(lam[m-1].items()): lam[m][tuple(a+b for a,b in zip(q,w))]+=c
rho=(8,6,4,2,0)
def sgn(p): 
    s=1
    for i in range(5):
        for j in range(i): s*=1 if p[j]<p[i] else -1
    return s
WG=[]
for p in itertools.permutations(range(5)):
    for e in itertools.product((1,-1),repeat=5):
        if e[0]*e[1]*e[2]*e[3]*e[4]>0: WG.append((sgn(p),tuple(e[i]*rho[p[i]] for i in range(5))))
def mult(m,hw): return sum(s*lam[m].get(tuple(h+r-x for h,r,x in zip(hw,rho,wr)),0) for s,wr in WG)

# ================================================================ tests
def main():
    t0=time.time(); lap=lambda m: print('%s  [%.0fs]'%(m,time.time()-t0),flush=True)
    rng=np.random.default_rng(3); cr=lambda n: rng.normal(size=n)+1j*rng.normal(size=n)
    l,lt,chi,cht=cr(2),cr(2),cr(2),cr(2); k=bisp(l,lt); et=bisp(l,cht); eb=bisp(chi,lt)      # k=l lt, top e=l cht, bottom e=chi lt
    assert max(abs(np.dot(k,x)) for x in (k,et,eb))<1e-12
    def run(ms,rs,e,nX=0):
        st=photon(e)
        for m,r in zip(ms,rs): st=charge(m,r,st,k)
        for _ in range(nX): st=X0(st,k)
        return st
    def fit(v,pol): A=np.stack([pol,k],1); c=np.linalg.lstsq(A,v,rcond=None)[0]; return c,np.linalg.norm(A@c-v)
    two=[r for r in itertools.product((0,1),repeat=4) if sum(r)==2]
    # A1 same alpha: every order, every choice of raised charge, and X0 acting on the whole cluster
    pol=readpol(run((0,1,2,3),two[0],et))[0]; worst=0; n=0
    for ms in itertools.permutations(range(4)):
        for rs in two:
            v,rest=readpol(run(ms,rs,et)); sg=round((v@np.conj(pol)/np.linalg.norm(pol)**2).real); assert not rest and abs(sg)==1
            worst=max(worst,np.linalg.norm(v-sg*pol)/np.linalg.norm(pol)); n+=1
    for rs,nx in (((0,1,0,0),1),((1,0,0,0),1),((0,0,0,0),2)):
        v,rest=readpol(run((0,1,2,3),rs,et,nx)); assert not rest; worst=max(worst,np.linalg.norm(v-pol)/np.linalg.norm(pol)); n+=1
    assert worst<1e-12
    c,r=fit(pol,eb); assert r<1e-12 and abs(np.dot(pol,k))<1e-12
    lap('A1 picture -1, four theta of one alpha: %d arrangements all give the same c e^-phi e\'.psi, e\' bottom, nothing else, to %.0e'%(n,worst))
    kk=1.3*np.conj(vec(0,-1)); tt=np.conj(vec(1,-1)); st=photon(tt)
    for m,r in zip((0,1,2,3),two[0]): st=charge(m,r,st,kk)
    K=np.linalg.norm(readpol(st)[0]); assert abs(K-1.3**2)<1e-12
    lap('   |e\'|/|e| at kappa=1.3, closed contours: %.4f = kappa^2.  Half per theta for the D(-1) edge (SWY 3.6) gives kappa^2/16, the SWY (3.8)/(3.7) ratio'%K)
    # A2 mixed alpha: single arrangements differ by a multiple of k; the antisymmetrised cluster has the covariant polarisation
    def perm(p): s=1; p=list(p); return np.prod([1 if p[i]<p[j] else -1 for i in range(4) for j in range(i+1,4)])
    def chi_of(v):      # e'=x lt with x a spinor
        M=np.array([bisp((1,0),lt),bisp((0,1),lt)]).T; x=np.linalg.lstsq(M,v,rcond=None)[0]; assert np.linalg.norm(M@x-v)<1e-11; return x
    av={}; spread={}
    for base in ((0,1,2,3),(4,1,2,3),(0,1,6,7),(4,5,6,3),(4,5,6,7)):
        xs=[]
        for p in itertools.permutations(range(4)):
            for rs in two: v,rest=readpol(run([base[i] for i in p],rs,et)); assert not rest; xs.append(perm(p)*chi_of(v))
        xs=np.array(xs); av[base]=xs.mean(0); d=xs-xs[0]; spread[base]=abs(d).max()/abs(xs[0]).max()
        assert np.linalg.norm(d[:,0]*l[1]-d[:,1]*l[0])<1e-11                                        # differences are along l, i.e. along k
    # covariance: with f_A=(theta^A l), x.z = (1/4) sum_A (theta^A z) prod_{B!=A} (theta^B l); up to one sign per component
    s0=abs(av[(0,1,2,3)]); N0=s0.max()/abs(l[1])**3
    for base,x in av.items():
        up=[m<4 for m in base]; nu=sum(up); nd=4-nu
        want=N0*np.array([nd/4*abs(l[1])**nu*abs(l[0])**max(nd-1,0), nu/4*abs(l[1])**max(nu-1,0)*abs(l[0])**nd])
        assert np.allclose(sorted([abs(x[0]),abs(x[1])]),sorted(want),atol=1e-11) ,(base,abs(x),want)
    assert spread[(0,1,2,3)]<1e-12 and min(spread[b] for b in ((4,1,2,3),(0,1,6,7)))>.1
    lap('A2 mixed alpha: single picture assignments differ by multiples of k (up to %.1f of the answer); the antisymmetrised cluster has the covariant one'%max(spread.values()))
    # A3 picture 0
    a=run((0,1,2,3),two[0],et,1)
    for rs in itertools.product((0,1),repeat=4):
        if sum(rs)==3: assert not add(a,run((0,1,2,3),rs,et),-1)
    assert not add(a,X0(photon(pol),k),-1)
    lap('A3 picture 0: three raised charges = X0 on the bottom photon, all terms')
    # A4 other numbers of theta
    zero=[run((m,),(1,),eb) for m in range(8)]+[run((0,1,2,3,m),rs,et) for m in range(4,8) for rs in itertools.product((0,1),repeat=5) if sum(rs)==3]
    zero+=[run((m,n_),rs,eb) for m in range(8) for n_ in range(8) if m!=n_ for rs in ((0,1),(1,0))]
    assert all(not z for z in zero)
    A32=run((0,),(0,),eb); A12=charge(0,1,X0(photon(eb),k),k); five=run((0,1,2,3,4),two[0]+(0,),et)
    assert A32 and A12 and five and not X0(A32,k) and not X0(five,k)
    same=run((0,),(0,),bisp(chi+.7*l,lt)); moved=np.sqrt(sum(abs(x)**2 for x in add(same,A32,-1).values())/sum(abs(x)**2 for x in A32.values())); assert moved>.1
    other=[]
    for e,ms,nr in ((et,(0,1,2,3),1),(et,(0,1,2,3),4)):
        st=run(ms,[1]*nr+[0]*(4-nr),e); other.append(len(st))
    assert min(other)>0
    lap('A4 bottom with 1 or 2 theta, top with 5: exactly 0 at pictures -1/2, -1.  At -3/2 and +1/2 they are NOT 0, X0 kills them, and they move with the photon gauge (%.2f)'%moved)
    # B ------------------------------------------------------------ weight <= 0 operators
    good=(Fr(-1),Fr(-1,2),Fr(0))
    T={(sec,p,g): dims(sec,p,g) for sec in 'UT' for p in (Fr(-2),Fr(-3,2),Fr(-1),Fr(-1,2),Fr(0),Fr(1,2)) for g in (-2,-1,0,1,2)}
    for p in good:
        for g in (-2,-1): assert not T['U',p,g] and not T['T',p,g]
        assert T['U',p,0]==({} if p==Fr(-1,2) else {'0':1}) and not T['T',p,0]
    assert T['U',Fr(-1),1]=={'0':11} and T['U',Fr(-1,2),1]=={'0':16} and T['U',Fr(0),1]=={'-1':1,'0':67}
    assert T['T',Fr(-1),1]=={'0':2} and T['T',Fr(-1,2),1]=={'0':4}
    assert T['U',Fr(-3,2),0]=={'0':32} and T['U',Fr(1,2),0]=={'0':16} and T['T',Fr(-3,2),0]=={'0':8} and T['T',Fr(1,2),0]=={'0':4} and min(map(Fr,T['U',Fr(-2),0]))==-2
    for sec,nm in (('U','D3-D3 (or D(-1)-D(-1))'),('T','D(-1)-D3')):
        print('   %s, ghost number 0, weight: count'%nm,{str(p):T[sec,p,0] for p in (Fr(-3,2),Fr(-1),Fr(-1,2),Fr(0),Fr(1,2))})
    lap('B  only c dxi e^-2phi (picture -1) and 1 (picture 0) can be gauge parameters; none at -1/2; none at all on a D(-1)-D3 strip; ghost number 1 there: just w, mu')
    # C ------------------------------------------------------------ SO(10) content of theta^m
    for nm,hw,w in (('1',(0,)*5,{0,16}),('10',(2,0,0,0,0),set()),('16',(1,)*5,{1}),('16bar',(1,1,1,1,-1),{15})): assert {m for m in range(17) if mult(m,hw)}==w
    lap('C  theta^m of all 16 zero modes contains 1 only at m=0,16, 10 never, 16 only at m=1: nothing for a vertical segment at a D(-1) neck')
    # D ------------------------------------------------------------ the wall is an exact term: prediction against the disc
    sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); sys.dont_write_bytecode=True
    import check_full_neck as F
    cv=lambda a,b: a[0]*b[0]*F.kd(0,1)+a[1]*b[1]*F.kd(0,-1)+a[0]*b[1]*F.kd(1,1)-a[1]*b[0]*F.kd(1,-1)
    x,w=np.polynomial.legendre.leggauss(10); u=(x+1)/2; w=w/u
    for s,g,a,b in ((2.34,.7,.5,-1),(3.3,.7,.5,-1),(2.34,.7,1,0),(3.3,.7,1,0),(2.34,.7,1,.4)):
        F.k2=cv((1,g),(1,0))*F.KB; F.bot2=cv((a,b),(1,0)); F.pol2[0]=F.bot2; f0=F.bareZ(s); kt=F.k1*(s/(F.AL*F.KT*F.KB)); R=F.Rf(s); want=-2*b/(b-g*a)
        A=lambda v: sum(F.dressed(4,0,s,(0,1),False,False,v,rp=.001,rm=.03).values())*v*v/f0
        br=lambda v: F.corrG([(F.FV(F.bot2,F.k2),F.Z(1.),F.k2),(F.lift(F.boson0(F.bot1,kt)),F.Z(v),kt)],F.wop(1),F.wop(-1))*v*v/f0
        I=2*s*sum(wi*(A(y)/R-br(y)) for c,wi in zip(u,w) for y in (c,1/c)); J=sum(wi*br(y) for c,wi in zip(u,w) for y in (c,1/c))
        L=sum(y.sum() for y in F.Ldist(4,0,s,(0,1),False,False,1e-5).values())/R/f0*2*s
        assert abs(I-want)<1e-3 and abs(L-want)<1e-3
        print('   s=%.2f, photon-2 gauge spinor (%.1f,%.1f): wall x 2s = %.4f by integration, %.4f from the segment, %.4f predicted; bare pair %.4f'%(s,a,b,I.real,L.real,want,J.real))
    lap('D  the -2/(2s) wall moves with the gauge of the other photon and vanishes in one gauge; the bare pair does not move')


if __name__=='__main__': main()
