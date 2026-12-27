"""Best fit over all matter searched (profile likelihood), for each data set and each cap. Differential evolution in 2N+1 numbers.
usage: fit.py lik.npz out.json 'dataset;cap;x;nt;N;gw;mass;seed' ..."""
import sys,json,numpy as np
from stars import *
from scipy.ndimage import map_coordinates
T=dict(np.load(sys.argv[1])) if len(sys.argv)>1 and sys.argv[1].endswith('npz') else None
SETS={'A':['J0740 Salmi24','J0437 Stammler26','J0614 Mauviard25','J0030 Kini26'],           # README row 1, real samples
 'Asn':['sn J0740','sn J0437S','sn J0614X','sn J0030'],                                     # the same with split normals, as README did
 'C24':['J0740 Salmi24','J0437 Choudhury24','J0614 Mauviard25','J0030 Kini26'],
 'M':['J0740 Salmi24','J0437 Miller26','J0614 Miller26','J0030 Kini26'],
 'Msn':['J0740 Salmi24','sn J0437M','J0614 Miller26','J0030 Kini26'],
 'Msym':['J0740 Salmi24','J0437 Miller, symmetric','J0614 Miller26','J0030 Kini26'],
 'MD':['J0740 Dittmann24','J0437 Miller26','J0614 Miller26','J0030 Kini26'],                # one team throughout, where it has a result
 'Q':['J0740 Salmi24','J0437 Qi26','J0614 Miller26','J0030 Kini26'],
 'QX':['J0740 Salmi24','J0437 Qi26','J0614 Mauviard25','J0030 Kini26'],
 'S+M':['J0740 Salmi24','J0437 Stammler26','J0614 Miller26','J0030 Kini26'],                # only J0614 changed
 'M+X':['J0740 Salmi24','J0437 Miller26','J0614 Mauviard25','J0030 Kini26'],                # only J0437 changed
 'no0437':['J0740 Salmi24','J0614 Mauviard25','J0030 Kini26'],
 'BW':['J0740 Salmi24','J0437 Choudhury24','sn J0030 Riley19']}                             # Brandes & Weise's NICER inputs
for k in list(SETS): SETS[k+'+R']=SETS[k]+['J1614 Mauviard26']                                # adds J1614's radius (then its mass is not counted twice)
q=np.linspace(.73,1,7); mc=1.186; m1=mc*(1+q)**.2/q**.6; m2=q*m1; W=16/13/(m1+m2)**5; w1=W*(m1+12*m2)*m1**4; w2=W*(m2+12*m1)*m2**4
def dense(seg):
    o=[]; u=np.linspace(0,1,9)[:-1,None]
    for M,R,L,pc in seg:
        t=np.log(np.c_[M,R,np.maximum(L,1e-9)]); d=np.exp((t[:-1,None]*(1-u)+t[1:,None]*u).reshape(-1,3)); o.append(np.r_[d,np.exp(t[-1:])])
    return o
def terms(seg,names,gw='low',mass=(1.937,.014),bw=None):
    o=dense(seg)
    if not o: return None
    a=np.concatenate(o); ij=[(a[:,0]-.9)/.01,(a[:,1]-6)/.05]; d=[map_coordinates(T[n],ij,order=1,mode='nearest').min() for n in names]; mm=a[:,0].max()
    if gw:
        best=1e2; Lm=[[],[]]
        for k,m in((0,m1),(1,m2)):
            for s in o: Lm[k].append(np.interp(m,s[:,0],s[:,2],left=np.nan,right=np.nan))
        for x in Lm[0]:
            for y in Lm[1]:
                t=w1*x+w2*y; t=t[np.isfinite(t)]
                if len(t): best=min(best,np.interp(t,T['Lg'],T['gw_'+gw]).min())
        d.append(best)
    for m,s in ([mass] if mass else [])+(bw or []): d.append((min(mm-m,0)/s)**2)
    return np.array(d),mm,a
class Prob:
    def __init__(s,ds,cap,x=None,nt=1.1,N=6,gw='low',mass=(1.937,.014),bw=None,band=None):
        s.names=SETS[ds]; s.cap,s.x,s.nt,s.N,s.gw,s.mass,s.bw,s.band=cap,x,nt,N,gw,(None if ds.endswith('+R') else mass),bw,band; s.dim=2*N; s.lo=np.array([0]+[0]*(N-1)+[0]*N,float); s.hi=np.array([1]+[1]*(N-1)+[1]*N,float)
    def mat(s,v): N=s.N; a=v[0] if s.band is None else s.band; return build(a,s.nt,.02+.9*v[1:N]**1.5,s.cap*np.clip(1.15*v[N:]-.075,0,1),s.x)
    def full(s,v): return terms(stable(*s.mat(v)),s.names,s.gw,s.mass,s.bw)
    def __call__(s,v):
        t=s.full(v); return 500. if t is None else float(t[0].sum())+(20*max(0,1.9-t[1]))
def de(f,rng,x0=(),npop=36,gens=260,tol=.004):
    n=f.dim; X=rng.random((npop,n)); 
    for i,x in enumerate(x0[:npop//2]): X[i]=x
    F=np.array([f(x) for x in X]); last=F.min(); 
    for g in range(gens):
        for i in range(npop):
            p=X[rng.choice(np.argsort(F)[:6])]; a,b=X[rng.integers(npop)],X[rng.integers(npop)]; Fw=rng.choice([.4,.6,.9]); c=X[i]+Fw*(p-X[i])+Fw*(a-b); k=rng.random(n)<rng.choice([.3,.9]); k[rng.integers(n)]=1
            y=np.where(k,c,X[i]); y=np.where(y<0,-y*.5*rng.random(),y); y=np.where(y>1,1-(y-1).clip(0,1)*.5*rng.random(),y); fy=f(y)
            if fy<=F[i]: X[i],F[i]=y,fy
        if g%50==49:
            if last-F.min()<tol and F.max()-F.min()<.3: break
            last=F.min()
    i=F.argmin(); return F[i],X[i]
def solve(P,seed=0,x0=(),runs=2,**k):
    b=(1e9,None)
    for s in range(runs): r=de(P,np.random.default_rng(100*seed+s),x0,**k); b=min(b,r,key=lambda z:z[0])
    return b
if __name__=='__main__':
    for job in sys.argv[3:]:
        ds,cap,x,nt,N,gw,mass,seed=job.split(';'); P=Prob(ds,float(eval(cap)),float(eval(x)) if x!='-' else None,float(nt),int(N),gw if gw!='-' else None); 
        if mass=='BW': P.mass=(1.908,.016); P.bw=[(2.01,.04),(2.35,.17)]
        if mass=='B': P.mass=(1.908,.016); P.bw=[(2.01,.04)]
        c,v=solve(P,int(seed)); d,mm,a=P.full(v); pe=P.mat(v); r=lambda m,k:float(a[np.argmin(abs(a[:,0]-m)),k])
        j=dict(job=job,chi2=round(c,3),terms=[round(float(z),2) for z in d],R14=round(r(1.4,1),2),L14=round(r(1.4,2)),R20=round(r(2.0,1),2),Mmax=round(float(mm),3),v=[round(float(z),4) for z in v])
        open(sys.argv[2],'a').write(json.dumps(j)+'\n'); print(job,j['chi2'],j['terms'],'R1.4',j['R14'],'L1.4',j['L14'],'R2.0',j['R20'],'Mmax',j['Mmax'],flush=True)
