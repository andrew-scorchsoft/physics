"""What a star's compactness alone proves, and the mass-radius lines once nuclear matter is trusted up to a density.
A: C needed to force dp/deps>s somewhere, and p/eps>x somewhere (with dp/deps<=1).
B: smallest radius at each mass when matter is a nuclear model to n_t, then only 0<=dp/deps<=s and, optionally, p<=eps/3.
   One jump at n_t, then the stiffest allowed matter; last stable star. Units 1e15 g/cm^3; one mass unit = 24.8447 suns, one length unit 36.696 km."""
import sys,os,csv,numpy as np
from trace import last,star
from caps import nuclear,MU,KMU,RHOS
KM=1.476625 # G Msun/c^2 in km
def eos(model,rm,s,de,trace,n=200):
    p,e=nuclear(model,rm*RHOS,n); k=np.diff(e)/np.diff(p); P=list(p);E=list(e[:-1])+[e[-1]+de];K=list(k)+[1/s]
    if trace and s>1/3:
        q=(E[-1]-P[-1]/s)/(3-1/s); 
        if q<=P[-1]: return None
        P.append(q);E.append(3*q);K.append(3.)
    return np.array(P),np.array(E),np.array(K),p[-1]
def crit(L,tol=1e-9):
    P,E,K,pm=L; g=pm*np.geomspace(1.0001,3e4,150); S=[star(P,E,K,x,1e-7) for x in g]; ok=[bool(r and r['ok']) for r in S]
    j=max((i for i in range(len(g)-1) if ok[i] and not ok[i+1]),default=None)
    if j is None: return None
    a,b=g[j],g[j+1]
    for _ in range(40): c=(a*b)**.5; r=star(P,E,K,c,tol); a,b=(c,b) if r['ok'] else (a,c)
    r=star(P,E,K,a,tol); return r['M']*MU,r['R']*KMU,r['C'],r['L']
def line(model,rm,s,trace):
    out=[]
    for de in np.concatenate([[0],np.geomspace(.01,20,40)]):
        L=eos(model,rm,s,de,trace); c=crit(L) if L else None
        if c: out.append((c[0],c[1],c[2],c[3],de))
    return np.array(out)
def rmin(T,m):
    i=np.argsort(T[:,0]); T=T[i]; return np.interp(m,T[:,0],T[:,1]) if T[0,0]<m<T[-1,0] else np.nan
if __name__=='__main__':
    print('A. C forces max dp/deps > s:  ',', '.join('%.3f:%.4f'%(s,last(s,10.)[1]['C']) for s in (.2,.25,1/3,.4,.5,.721,1.)))
    print('   C forces max p/eps > x (dp/deps<=1): ',', '.join('%.3f:%.4f'%(x,last(1.,x)[1]['C']) for x in (.1,.15,.2,.25,.3,1/3,.4,.5,.6)))
    ms=(1.0,1.4,1.7,2.0,2.073,2.35); w=csv.writer(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'../rmin.csv'),'w')); w.writerow(['claim','model','trusted_to','max_mass']+['Rmin_%g'%m for m in ms])
    print('B. least radius in km at M =',ms)
    for name,s,tr in (('cs2<=1/3',1/3,False),('p<=eps/3',1.,True),('causal',1.,False)):
        print('  ',name,'no crust:',[round(KM*m/last(s,1/3 if tr else 10.)[1]['C'],2) for m in ms]); w.writerow([name,'none',0,'']+[round(KM*m/last(s,1/3 if tr else 10.)[1]['C'],3) for m in ms])
        for model,rm in (('SLy',.5),('SLy',1.),('SLy',1.5),('SLy',2.),('WFF1',1.),('MS1',1.),('WFF1',1.5),('MS1',1.5)):
            T=line(model,rm,s,tr); r=[round(float(rmin(T,m)),2) for m in ms]; print('  ',name,model,rm,'Mmax %.3f'%T[:,0].max(),r,flush=True); w.writerow([name,model,rm,round(T[:,0].max(),3)]+r)
