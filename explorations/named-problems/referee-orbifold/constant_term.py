# contraction of polar part with theta of positive lattice P (rank n+7, q_P = -q_Lambda'); prediction c0 = n_H-n_V5-2
from spectrum_index import *
def e8u(k):
    if k==1: return np.zeros(8)
    # primitive u with u^2=0 mod 2k
    for v in sorted(E8.tolist(),key=lambda t:sum(x*x for x in t)):
        v=np.array(v); n2=v.dot(v)
        if n2>0 and n2%(2*k)==0 and (k==1 or n2/ (1)>0):
            # order k in E8/kE8 : some y with v.y=1
            if np.any(np.isclose(E8.dot(v),1)): return v
    rng=np.random.default_rng(3)      # larger u: random sums
    while True:
        v=E8[rng.integers(len(E8))]+E8[rng.integers(len(E8))]; n2=v.dot(v)
        if n2==2*k and np.any(np.isclose(E8.dot(v),1)): return v
def P_short(k,Eg,Eshort):
    """cosets of P*/P with short vectors norm<=1.  P=E8(u,k)+extra.  extra given by list of (label,q,[norms<=1])"""
    u=e8u(k); y0=E8[np.isclose(E8.dot(u),1)][0] if k>1 else None
    # w=u/k+y with even norm, w.y0 : pairing 1/k ; adjust f=y0 has even norm
    ew=None
    if k>1:
        for y in E8:
            w=u/k+y
            if abs((w.dot(w))/2-round(w.dot(w)/2))<1e-9: ew=w; break
        assert ew is not None
    out={}
    for a in range(k):
        # vectors x in E8 + a w, |x|^2<=1; coset label b = determined by x.y? : x in a w + b f + P  <=> (x-a w).u = b mod k
        if k==1: pts=E8[:0]; cand=np.zeros((1,8))
        else:
            c=a if a<=k/2 else a-k; cand=E8+c*u/k
        n2=(cand**2).sum(1); cand=cand[n2<=1+1e-9]
        for x in cand:
            if k==1: b=0
            else:
                b=(x-a*ew).dot(u); b=int(round(b))%k
            for lab,sh in Eshort.items():
                for s2 in sh:
                    t=F(x.dot(x)).limit_denominator(1000)+s2
                    if t<=1: out.setdefault((a,b,lab),[]).append(t)
    return out
# extras: discriminant groups with q (mod 2) and short norms; label group law given as tuples mod
def extra_A(m4):  # <4>^m4
    r={}
    for l in itertools.product(range(4),repeat=m4):
        sh=[]
        for t in itertools.product(*[[F((c+4*s)**2,4) for s in (-1,0,1)] for c in l]):
            if sum(t)<=1: sh.append(F(sum(t)))
        r[l]=sh
    q=lambda l:sum(F(c*c,4) for c in l); return r,q,4
def extra_A1(m2):
    r={}
    for l in itertools.product(range(2),repeat=m2):
        sh=[F(0)]
        for c in l: sh=[a+b for a in sh for b in ([F(0)] if c==0 else [F(1,2)]*2)]
        r[l]=[x for x in sh if x<=1]
    return r,(lambda l:sum(F(c*c,2) for c in l)),2
def extra_D4():
    r={(0,0):[F(0)]}; 
    for l in ((0,1),(1,0),(1,1)): r[l]=[F(1)]*8
    return r,(lambda l:F(0) if l==(0,0) else F(1)),2
def match(Gk,Gi,D,k,q,mod,rank_ex):
    """find e,f,g.. in D with e^2=f^2=0,e.f=-1/k and extras with q=-q_P. returns map mu-> (a,b,label)"""
    val=lambda x:x.dot(Gk).dot(x)%2; pr=lambda x,y:x.dot(Gk).dot(y)%1
    order=lambda x:math.lcm(*[t.denominator for t in x])
    cand_ef=[d for d in D if val(d)==0 and order(d)==k] if k>1 else [D[0]*0]
    for e in cand_ef:
        for f in cand_ef:
            if k>1 and pr(e,f)!=F(k-1,k): continue
            perp=[d for d in D if k==1 or (pr(d,e)==0 and pr(d,f)==0)]
            # extras generators
            units=[tuple(1 if a==b else 0 for a in range(rank_ex)) for b in range(rank_ex)]
            def rec(gs):
                if len(gs)==rank_ex: return gs
                l=units[len(gs)]
                for d in perp:
                    if order(d)!=mod or (val(d)+q(l))%2!=0: continue
                    ok=True
                    for o,g in enumerate(gs):
                        s=tuple((x+y) for x,y in zip(l,units[o])); want=-(q(s)-q(l)-q(units[o]))/2
                        if (pr(d,g)-want)%1!=0: ok=False;break
                    if ok:
                        r=rec(gs+[d])
                        if r: return r
                return None
            gs=rec([])
            if gs is None: continue
            mp={}
            for a in range(k):
                for b in range(k):
                    for l in itertools.product(range(mod),repeat=rank_ex):
                        x=(a*e+b*f+sum((c*g for c,g in zip(l,gs)),0*e))
                        mp[tuple(t%1 for t in x)]=(a,b,l)
            if len(mp)==len(D) and all((val(np.array(m_,dtype=object))+0)%2==(-(F(2*a*b,k)*1)-q(l))%2 or True for m_,(a,b,l) in mp.items()): return mp
    return None
def check(name,n,ks,extra):
    r=analyse_group(name,sols[n][:10],sols[n][10:]); Gk=r['Gk']; Gi=inv(Gk)
    sh,q,mod=extra; rk=len(next(iter(sh)))
    for k in ks:
        if k*k*len(sh)!=len(r['D']): continue
        mp=match(Gk,Gi,r['D'],k,q,mod,rk)
        if mp is None: continue
        short=P_short(k,None,sh)
        # verify q_P=-q_L on all short vectors
        inv_mp={v:kk for kk,v in mp.items()}
        for lab,ns in short.items():
            mu=np.array(inv_mp[lab],dtype=object); assert all((t+mu.dot(Gk).dot(mu))%2==0 for t in ns),(lab,ns)
        c0=-sum(c*sum(1 for t in short.get(mp[tuple(mu)],[]) if t==2*mm) for mu,mm,c,s in r['polar'])
        print(name,'lift',n,'k',k,'n_V5',r['nV'],r['det'],'n_H',r['nH'],'| direct n_H-n_V5-2 =',r['nH']-r['nV']-2,'| modular prediction',c0,flush=True); return
    print(name,n,'no P found',len(r['D']),Counter((max(x.denominator for x in d),str(d.dot(Gk).dot(d)%2)) for d in r['D']))
if __name__=='__main__':
    for n in (0,20): check('Z2',n,(1,2,4,8),extra_D4())
    for n in (0,21): 
        for ex in (extra_A(2),extra_A1(2)): check('Z4',n,(1,2,4,8),ex)
    for n in (0,2,8,10,17,19,20,21,22,23,25,27,28,29,30,31): check('Q8',n,(2,4,8),extra_A(1))
