"""Referee 2: the project's own 'one jump' floor (jump at nt=1, SLy, top exactly 2 suns). Is that star on a separate branch? Jump against Seidov's limit."""
from referee2_crit import *
for s in (1/3,.5,.7,1.):
    E=EOS('SLy',1.); sd=.5+1.5*E.p/E.e; H=np.linspace(.15,1.3,90)
    top=lambda x:max(r['M'] for r in (tail(E,s,x*E.e).star(E.h+d,1,60) for d in H) if r)
    x=brentq(lambda x:top(x)-2,.3,60,xtol=1e-4); T=tail(E,s,x*E.e); hm=max(H,key=lambda d:T.star(E.h+d)['M'])
    f=brentq(lambda d:T.star(E.h+d,1,150)['M']-1.4,.02,hm); q=T.star(E.h+f,1,150); g=[T.star(E.h+d,1,250) for d in np.geomspace(2e-4,.1,60)]; j=E.star(E.h,1,250)['M']; k=min(range(60),key=lambda i:g[i]['M'])
    print('s %.3f jump/e %.3f Seidov %.3f; jump star %.4f, falls to %.4f; Lam(1.4) %.2f R %.2f; unstable stars in the gap: %s'%(s,x,sd,j,g[k]['M'],q['Lam'],q['R'],any(not r['ok'] for r in g)))
