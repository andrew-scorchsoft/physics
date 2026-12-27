# Why does (or doesn't) a pair with h=-1 on the right-moving plane of I close at the norm -20 loci?
from points import *
from loci_theirs import LOC, amb6, perp_all
l=file21; G=group(*l); gens=[Lift(Mi,l[0]),Lift(Mj,l[1])]; M=Model(*l); cache={}
for nm in ('P1','P2'):
    f=perp_all([amb6(v) for v in LOC[nm]])[0]; hm=-refl(f); print(nm,'f',[str(t) for t in f],'f^2',nrm(f))
    rs=rootsperp(f); hs=[('1',IdI),('-1',hm)]+[('s%d'%k,h) for k,h in enumerate(rs)]
    for a,h in hs: print('  h',a,'normalisers',[(c['ln'],c['rn'],c['sg']) for c in usable(h,G,gens,cache)])
    for (a,h1),(b,h2) in itertools.product(hs,hs):
        cn=Counter()
        for R1 in usable(h1,G,gens,cache):
            for R2 in usable(h2,G,gens,cache):
                if not orth(R1['r'],R2['r']): continue
                sp_=spin_ok(R1,R2,f,gens,G); ph=phases(R1,R2,G,gens) is not None if (sp_ or cn[(sp_,'tested')]<6) else None
                cn[(sp_,'tested')]+=1; cn[('spin relations',sp_,'lattice phases',ph)]+=1
        if cn: print('   pair',a,b,{k:v for k,v in cn.items() if k[1]!='tested'},flush=True)
