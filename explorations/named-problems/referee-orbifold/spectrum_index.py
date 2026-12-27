# (a) massless counting in every sector for G=Z2,Z4=<i>,Q8;  (b) independent constant-term check:
# right-moving BPS index F_mu (4d, after extra circle U) contracted with theta of a positive lattice P in the
# dual genus is a scalar weight-2 form, so c_0(0) = - sum_polar c_mu(-m) r_{P,mu}(2m).  c_0(0) must equal n_H - n_V5 - 2.
from scan import *
from inv import fixed_all, sub_trivial
import sys
from collections import Counter
def E8vecs(maxn):
    out=[]
    for half in (0,1):
        rng=[x/2 for x in range(-5,6) if x%2==half]
        def rec(pre,left):
            if len(pre)==8:
                if sum(pre)%2==0: out.append(pre)
                return
            for x in rng:
                if x*x<=left+1e-9: rec(pre+[x],left-x*x)
        rec([],maxn)
    return np.array(out)
E8=E8vecs(8) if 'constant' in sys.argv[0] else None
ipA=lambda a,b:a.dot(et).dot(b)
Q4=[F(a,4) for a in range(-4,5)]
def dgroup(V):
    Gk=V.T.dot(Gf).dot(V); Gi=inv(Gk); r=len(Gk); S={tuple([F(0)]*r)}; f=list(S)
    while f:
        nf=[]
        for s in f:
            for a in range(r):
                t=tuple((x+y)%1 for x,y in zip(s,Gi[:,a]))
                if t not in S: S.add(t); nf.append(t)
        f=nf
    return Gk,Gi,[np.array(s,dtype=object) for s in S]
def analyse_group(name,ai,aj,verbose=False):
    gi=Lift(Mi,ai); gj=Lift(Mj,aj); m=gi*gi; gk=gi*gj
    if name=='Q8': Ms,gens,order4=[Mi,Mj],[gi,gj],{'i':gi,'j':gj,'k':gk}
    if name=='Z4': Ms,gens,order4=[Mi],[gi],{'i':gi}
    if name=='Z2': Ms,gens,order4=[Mi**2],[m],{}
    rig={'Q8':[X['i'],X['j'],X['k']],'Z4':[X['j'],X['k']],'Z2':[]}[name]
    nel={'Q8':4,'Z4':2,'Z2':1}[name]     # order of G/<-1>
    V0=fixed_all(Ms); L1=sub_trivial(V0,[[g.s(V0[:,b]) for b in range(V0.shape[1])] for g in gens])
    Gk,Gi,D=dgroup(L1); n=V0.shape[1]-1   # signature (1,n)
    zero=0*X['i']
    cache={}
    def halfhypers(pinv,r2):   # invariant left half-hypers from right NS- vacuum with rigid norm r2
        rhos=[]
        for c in itertools.product(Q4,repeat=len(rig)):
            if sum(x*x for x in c)!=r2: continue
            p=pinv+sum((a*b for a,b in zip(c,rig)),zero)
            if incoset(m,p): rhos.append((c,p))
        tot=2.0*len(rhos)
        for h,g in order4.items():
            for c,p in rhos:
                if (act(g.M,p)==p).all(): tot+=(gauss(g,[p])[0]*OC*FERM).real
        q=tot/nel; assert abs(q-round(q))<1e-6,(q,); return round(q)
    # massless spectrum
    nV={'Z2':14,'Z4':8,'Q8':5}[name]; det_={'untw':nV}
    if incoset(m,zero): det_['m']={'Z2':8,'Z4':4,'Q8':2}[name]
    for h,g in order4.items():
        dg=16/float(det(kdata(g)[1])); assert abs(dg-1)<1e-9
        if incoset(g,zero): det_[h]=4 if name=='Z4' else 2
    nH2=halfhypers(zero,1); nVt=sum(det_.values())
    # polar part
    polar=[]
    r2s=sorted({F(sum(x*x for x in c)) for c in itertools.product(Q4,repeat=len(rig)) if sum(x*x for x in c)<1})
    for mu in D:
        p=Bf.dot(L1.dot(mu)); pp=ipA(p,p)/2
        for r2 in r2s:
            mm=F(1,2)-r2/2
            if (pp+mm).denominator!=1: continue
            h=halfhypers(p,r2)
            if h: polar.append((mu,mm,F(h,2),'m'))
        for h,g in order4.items():
            for sgn_g,gg in ((1,g),(-1,g*m)) if name=='Z4' else ((1,g),):
                for c in (Q4 if name=='Q8' else [F(0)]):
                    if c*c<F(1,2):
                        mm=F(1,4)-c*c/2
                        if (pp+mm).denominator==1 and incoset(gg,p+(c*X[h] if name=='Q8' else zero)): polar.append((mu,mm,F(1,2),h))  # right NS ground: single weight (-1/2,0,0,0) in V+u
    pc=Counter()
    for mu,mm,c,s in polar: pc[(s,str(mm))]+=c
    return dict(nV=nVt,det=det_,nH=F(nH2,2),L1=L1,D=D,Gk=Gk,polar=polar,pc=dict(pc),n=n)
if __name__=='__main__':
    seen={}
    for name in ('Z2','Z4','Q8'):
        for n in range(32):
            a=analyse(sols[n][:10],sols[n][10:])
            if not all(a['LM'].values()): continue
            r=analyse_group(name,sols[n][:10],sols[n][10:])
            key=(name,r['nV'],str(r['det']),str(r['nH']),len(r['D']),str(sorted(r['pc'].items())))
            seen.setdefault(key,[]).append(n)
    for k,v in seen.items(): print(k,'lifts',v)
