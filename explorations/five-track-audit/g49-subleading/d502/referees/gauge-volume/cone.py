"""Repeat the spectator-rate H^1 (weight 2) and the spectator H^0 (weight 6) on the rank-one cone gamma=s t: y monomials identified by (multiset a, multiset A)."""
import runpy,sys
sys.argv=['x']
src=open('spectator_coh.py').read().split("p0=2147483629")[0]
exec(src)
p0=2147483629
def q(p):   # quotient by the 2x2 minors of y
    r=defaultdict(int)
    for (e,o),c in p.items():
        ys=[EV[i] for i in e if EV[i][0]=='y']; rest=tuple(i for i in e if EV[i][0]!='y')
        r[(rest,tuple(sorted(n[1] for n in ys)),tuple(sorted(n[2] for n in ys)),o)]+=c
    return {k:v for k,v in r.items() if v}
bad=0
def H(W2,g,name,dfun):
    Bm=[p for s,p in invariants(W2,g-1)]; B=[p for s,p in invariants(W2,g)]
    dimB=rankp([q(p) for p in B],p0)
    rin=rankp([q(dfun(p)) for p in Bm],p0); rout=rankp([q(dfun(p)) for p in B],p0)
    h=dimB-rin-rout; print(name,'cochains',dimB,'image',rin,'rank out',rout,'H =',h,flush=True); return h

ny=lambda k:len(k[1])
def classes(W2,g,dfun):
    Bm=[p for s,p in invariants(W2,g-1)]; B0=invariants(W2,g); B=[p for s,p in B0]
    im=[q(dfun(p)) for p in Bm]
    # kernel of d on quotient (exact rationals)
    ker=kernel_full([q(dfun(p)) for p in B]); reps=[q(comb(v,B)) for v in ker]; reps=[r for r in reps if r]
    base=[x for x in im if x]; r=rankp(base,p0); new=[]
    for x in reps:
        if rankp(base+[x],p0)>r: base.append(x); r+=1; new.append(x)
    # can the gamma^0 part of each class be removed by exact terms?  rank of gamma^0 projections
    g0=lambda L:[{k:v for k,v in x.items() if ny(k)==0} for x in L]
    ri=rankp([x for x in g0(im) if x],p0); rt=rankp([x for x in g0(im+new) if x],p0)
    print('   classes',len(new),'of which with irremovable gamma^0 part',rt-ri,flush=True)
    for x in new:
        secs=defaultdict(int)
        for (e,a,A,o),v in x.items(): secs[(len(a),)+tuple(sorted(grp(EV[i]) for i in e))+tuple(sorted(grp(OD[i]) for i in o))]+=1
        print('    ',[k for k in sorted(secs)][:14],len(secs))
    return new
print('control, unprimed weight 6 gh0 on the cone')
def sec0(W2,gh): return [s for s in _sec(W2,gh) if not any(dict(zip(GR,s))[x] for x in plus+minus)]
coh.sectors=sec0
hc=H(12,0,'unprimed',delta); bad|=hc
h1=H(4,1,'scalar rate gh1 weight 2, cone',delta); bad|=h1
coh.sectors=sec2
H(12,0,'spectator gh0 weight 6, cone',dl); classes(12,0,dl)
H(8,0,'spectator gh0 weight 4, cone',dl); classes(8,0,dl)
sys.exit(1 if bad else 0)
