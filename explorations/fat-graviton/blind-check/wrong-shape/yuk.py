import sys,re;sys.path.insert(0,sys.argv[1])
from fitlib import *
tx=open(HERE+'/thesis.txt').read().split('11.4   Yukawa Fits')[-1]; T={}
for l in tx.splitlines():
    v=l.replace('×10','e').replace('±',' ').split()
    if len(v)==7:
        try: v=[float(x) for x in v]
        except ValueError: continue
        T[v[0]]=v
N=Tab(newton())
prB=dict(s=(.00305,.0014),eps=(.0002,.0004),g=(1.,.0047),x=(0,.004),y=(0,.003))
F={'A':Fit(N,prB),'B':Fit(N,prB,norm120=.987)}
c0={k:2*f.fit().cost for k,f in F.items()}; print(c0)
print('lam | thesis a sig chi2drop +a95 -a95| A: a sig drop | B: a sig drop +a95 -a95')
for lam in (.005,.0071,.01,.014,.02,.028,.04,.05,.071,.1,.14,.2,.5,2.):
    if lam not in T: print('no',lam); continue
    t=T[lam]; Y1=Tab(yuk(lam)); o=[]
    for k,f in F.items():
        r=f.fit((Y1,),free=(np.array([t[1]]),np.array([t[2]]))); C=np.linalg.inv(r.jac.T@r.jac); a,sg=r.x[5],C[5,5]**.5
        o+=[a,sg,c0[k]-2*r.cost]
        if k=='B':
            from scipy.optimize import brentq
            for sd in(1,-1):
                g=lambda q:2*f.fit((Y1,),fix=(q,),p0=r.x).cost-2*r.cost-6.17
                hi=a+sd*sg*2
                while g(hi)<0: hi+=sd*sg
                o.append(brentq(g,a,hi,rtol=1e-3))
    print(lam,'|',*('%.3g'%x for x in (t[1],t[2],274.99-t[6],t[3],t[4])),'|',*('%.3g'%x for x in o[:3]),'|',*('%.3g'%x for x in o[3:]),flush=True)
