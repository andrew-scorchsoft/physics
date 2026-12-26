"""How light can a star on a second branch be, once a first branch has reached M0? If it can't be as light as m, the
one-jump floor on Lambda(m) has no loophole of this kind.
First branch: optional jump de1 and slope factor f at rho_m, central pressure raised by 'extra' past the point where it weighs M0.
Then a jump e2, slope s*(1/f2). usage: loophole.py [random N seed]. Writes loophole.csv"""
import csv,os,sys,numpy as np
from anchored import *
def setup(s,rm,M0,de1=0.,f=1.):
    P,E,K,pm=eos(rm*RHOS,s,[(0,de1,f)]); pk=peak(P,E,K,pm*1.02,50,100)
    if pk is None or pk[1]['M']*MU<M0: return None
    a,b=pm,pk[0]
    for _ in range(45):
        c=.5*(a+b); a,b=(a,c) if star(P,E,K,c,1e-9)['M']*MU>M0 else (c,b)
    return pm,b
def lightest(s,rm,S,e2,de1=0.,f=1.,extra=1.,f2=1.,n=90):
    """Lightest and heaviest star on a branch that is separated from the first one, and the least Lambda there."""
    pm,pt=S; q=(pt-pm)*extra; P,E,K,_=eos(rm*RHOS,s,[(0,de1,f),(q,e2,f2)]); g=np.geomspace((pm+q)*1.0005,8*s*E[-1]+3*pt,n)
    T=[star(P,E,K,x,1e-8) for x in g]; ok=[bool(t and t['ok']) for t in T]
    if ok[0]: return None        # small jump: the first branch simply goes on
    i=[j for j in range(1,n) if ok[j] and not ok[j-1]]
    if not i: return None
    a,b=g[i[0]-1],g[i[0]]
    for _ in range(30):
        c=(a*b)**.5; r=star(P,E,K,c,1e-8); a,b=(a,c) if r['ok'] else (c,b)
    return star(P,E,K,b,1e-9)['M']*MU, max(T[j]['M'] for j in range(n) if ok[j])*MU, min(T[j]['L'] for j in range(n) if ok[j])
def scan(s,rm,M0,ne=150,**kw):
    S=setup(s,rm,M0,kw.get('de1',0.),kw.get('f',1.))
    if S is None: return None
    r=[(lightest(s,rm,S,e2,**kw),e2) for e2 in np.geomspace(.01,300,ne)]; r=[(*x[0],x[1]) for x in r if x[0]]
    return (min(r)[0],max(x[1] for x in r),min(x[2] for x in r),min(x[3] for x in r)) if r else 'no second branch'
if __name__=='__main__':
    if sys.argv[1:2]==['random']:
        N,R=int(sys.argv[2]),np.random.default_rng(int(sys.argv[3])); s=float(eval(sys.argv[4])); best=(0,);cnt=hit=0
        while cnt<N:
            de1=R.uniform(0,.12)*(R.random()<.5);f=1/R.uniform(.5,1) if R.random()<.5 else 1.; S=setup(s,1.,2.,de1,f)
            if S is None: continue
            for _ in range(20):
                ex=R.choice([1.,1+R.exponential(.3)]);e2=10**R.uniform(-1,2.2);f2=1/R.uniform(.5,1) if R.random()<.2 else 1.;cnt+=1
                r=lightest(s,1.,S,e2,de1,f,ex,f2)
                if r:
                    hit+=1
                    if r[1]>best[0]: best=(r[1],r[2],de1,f,ex,e2,f2)
        print('random at s=%.3f, rho_m=1, M0=2:'%s,cnt,'trials',hit,'with a second branch; heaviest star on one:',best); sys.exit()
    out=[]
    for rm in (1.,1.5,2.):
        for s in (1/3,.36,.4,.45,.5,.6,.7,.85,1.):
            r=scan(s,rm,2.); print(rm,round(s,3),r,flush=True)
            out.append([rm,s,2.]+(['']*4+['cap too low for 2 suns'] if r is None else ['']*4+[r] if isinstance(r,str) else ['%.4g'%x for x in r]+['']))
    with open(os.path.join(os.path.dirname(__file__),'../results/loophole.csv'),'w') as h:
        w=csv.writer(h); w.writerow('rho_m_over_saturation s heaviest_first_branch second_branch_mass_min second_branch_mass_max least_Lambda smallest_jump_1e15 note'.split()); w.writerows(out)
