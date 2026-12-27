"""Prior-free test of a cap s on dp/deps beyond a trusted nuclear density: the best joint fit to several stars over ALL matter we can search,
compared with the best fit when s=1. Fast phase changes, no rotation correction. No prior on matter: a likelihood ratio, not a Bayes factor.
Stars enter as split normals built from the quoted medians and 68% ranges (radius priors in those papers are flat). usage: joint.py model n_t set s [x]"""
import sys,os,csv,numpy as np
from trace import star
from caps import nuclear,MU,KMU,RHOS
H=os.path.dirname(os.path.abspath(__file__)); G=np.genfromtxt(os.path.join(H,'../gw170817_likelihood.csv'),delimiter=',',names=True)
S={'J0740 Salmi24':(2.073,.069,.069,12.49,.88,1.28),'J0437 Choudhury24':(1.418,.037,.037,11.36,.63,.95),'J0437 Stammler26':(1.377,.034,.038,11.35,.39,.40),
   'J0437 Miller25':(1.418,.044,.044,13.45,1.65,1.65),'J0437 Qi26':(1.38,.03,.03,13.25,.35,.34),'J0740 Huang26':(2.069,.069,.069,11.587,.40,.44),
   'J0952 optical':(2.35,.17,.17,11.5,1e3,1e3),'J0614 Mauviard25':(1.44,.07,.06,10.29,.86,1.01),'J0614 Miller26':(1.44,.07,.06,11.325,1.445,1.445),
   'J0030 Kini26':(1.43,.17,.20,12.68,1.04,1.31)}
SETS={'xpsi':['J0740 Salmi24','J0437 Stammler26','J0614 Mauviard25','J0030 Kini26'],'xpsi24':['J0740 Salmi24','J0437 Choudhury24','J0614 Mauviard25','J0030 Kini26'],
      'qi':['J0740 Salmi24','J0437 Qi26','J0614 Miller26','J0030 Kini26'],'miller':['J0740 Salmi24','J0437 Miller25','J0614 Miller26','J0030 Kini26'],'brandes':['J0740 Salmi24','J0437 Choudhury24','J0952 optical','J0030 Kini26'],'huang':['J0740 Huang26','J0437 Stammler26','J0614 Mauviard25','J0030 Kini26'],'gwonly':['J0740 Salmi24']}
def sn(x,m,lo,hi): d=x-m; return np.where(d<0,(d/lo)**2,(d/hi)**2)
def seq(P,E,K,pm,n=46):
    g=np.geomspace(.05*pm if pm>.002 else .3*pm,2e3*pm,n); R=[star(P,E,K,x,1e-6) for x in g]; seg=[];cur=[]
    for r in R:
        if r and r['ok']: cur.append((r['M']*MU,r['R']*KMU,r['L']))
        elif cur: seg.append(np.array(cur));cur=[]
    if cur: seg.append(np.array(cur))
    u=np.linspace(0,1,9)[:-1]; out=[]
    for c in seg:
        if len(c)<2: out.append(c); continue
        l=np.log(c); out.append(np.exp(np.concatenate([(l[:-1,None]*(1-u[:,None])+l[1:,None]*u[:,None]).reshape(-1,3),l[-1:]])))
    return np.concatenate(out) if out else np.zeros((0,3))
def chi(T,names,detail=False):
    if len(T)<3: return 1e3
    M,R,L=T.T; d=[]
    for n in names: m,ml,mh,r,rl,rh=S[n]; d.append((sn(M,m,ml,mh)+sn(R,r,rl,rh)).min())
    j=np.where(np.abs(M-1.365)<.03)[0]; lam=L[j].min() if len(j) else (0. if M.max()<1.365 else 3000.); d.append(-2*np.log(max(np.interp(lam,G['binary_deformability'],G['low_spin']),1e-9)))
    d.append(float(sn(min(M.max(),1.937),1.937,.014,.014)))   # J1614-2230
    return d if detail else sum(d)
class Fit:
    def __init__(F,model,rm,s,names,nseg=4,x=None):
        F.p,F.e=nuclear(model,rm*RHOS,40); F.k=np.diff(F.e)/np.diff(F.p); F.pm=F.p[-1]; F.s=s; F.n=nseg; F.names=names; F.x=x
    def mat(F,v):
        n=F.n; P=list(F.p[:-1]);E=list(F.e[:-1]);K=list(F.k); p,e=F.p[-1],F.e[-1]
        for i in range(n):
            e+=max(0.,v[i])**2*.5; k=1/F.s+max(0.,v[n+i])**2; q=p*np.exp(abs(v[2*n+i])+.05) if i<n-1 else np.inf
            if F.x and k<1/F.x:                      # split the layer where p reaches x*eps, then follow p = x*eps
                c=max((e-k*p)/(1/F.x-k),p)
                if c<q:
                    if c>p*(1+1e-12): P.append(p);E.append(e);K.append(k); e+=k*(c-p); p=c
                    k=1/F.x; e=max(e,p/F.x)
            P.append(p);E.append(e);K.append(k); e+=k*(q-p) if i<n-1 else 0; p=q
        return P,E,K
    def __call__(F,v): return chi(seq(*F.mat(v),F.pm),F.names)
def best(F,seeds=(0,1),maxiter=45):
    from scipy.optimize import differential_evolution,minimize
    n=F.n; B=[(-1,1.2)]*n+[(-3,3)]*n+[(.05,2.)]*(n-1); bst=(1e9,None)
    # one-jump family first: it gives the least radii
    for a in np.linspace(0,1.,41):
        v=np.array([a]+[0]*(n-1)+[0]*n+[1.]*(n-1)); c=F(v); bst=min(bst,(c,tuple(v)))
    for sd in seeds:
        o=differential_evolution(F,B,seed=sd,maxiter=maxiter,popsize=6,x0=np.clip(bst[1],[b[0] for b in B],[b[1] for b in B]),polish=False,tol=1e-6); bst=min(bst,(o.fun,tuple(o.x)))
    o=minimize(F,bst[1],method='Nelder-Mead',options=dict(maxfev=500)); return min(bst,(o.fun,tuple(o.x)))
if __name__=='__main__':
    model,rm,st,s=sys.argv[1],float(sys.argv[2]),sys.argv[3],float(eval(sys.argv[4])); x=float(eval(sys.argv[5])) if len(sys.argv)>5 else None
    F=Fit(model,rm,s,SETS[st],x=x); c,v=best(F); T=seq(*F.mat(v),F.pm); d=chi(T,F.names,True); i=np.argmin(abs(T[:,0]-1.4)); j=np.argmin(abs(T[:,0]-2.0))
    print(model,rm,st,'%.3f'%s,x and round(x,3),'chi2 %.2f'%c,'| each star, GW, Mmax:',np.round(d,2),'| R1.4 %.2f L1.4 %.0f R2.0 %.2f Mmax %.2f'%(T[i,1],T[i,2],T[j,1],T[:,0].max()),flush=True)
