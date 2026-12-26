"""Referee: direct scans. First branch (jump de1 at nt, sound s) reaches 2 Msun, big jump de2 at p_t, sound s again.
Prints, for fast and slow conversion, the least Lambda(1.4) and the heaviest star on the last (disconnected) branch."""
import sys
from referee_search import *
import warnings; warnings.filterwarnings("ignore")
def pcrit(base,de1,s1,M0=2.0):
    "pressure (MeV/fm3, above p_t0) at which the first branch first reaches M0"
    a=build(base,[(de1,s1,1)]); h0=a[len(a)-1].h0; hc=h0+np.linspace(1e-4,1.2,400); o=seq(a,hc,12); 
    i=np.argmax(o[:,0]>=M0); 
    if o[:,0].max()<M0: return None
    h=np.interp(M0,o[i-1:i+1,0],hc[i-1:i+1]); q=a[len(a)-1]; k=1+1/s1; w=q.c*np.exp(k*(h-h0)); return (w-q.c)/k/MEV
def last(arr,col,n=400,M=1.4):
    h0=arr[len(arr)-1].h0; hc=h0+np.geomspace(1e-5,1.5,n); o=seq(arr,hc,12); m=o[:,0]
    ok=(o[:,col]==0)&(o[:,2]>1); 
    if col==4: ok&=np.gradient(m,hc)>0
    b=np.inf
    for i in range(n-1):
        if ok[i] and ok[i+1] and (m[i]-M)*(m[i+1]-M)<=0: b=min(b,o[i,2]+(o[i+1,2]-o[i,2])*(M-m[i])/(m[i+1]-m[i]))
    return (m[ok].max() if ok.any() else 0, m[ok].min() if ok.any() else 0, b)
if __name__=="__main__":
    for s,nt in ((1/3,1.),(1/3,.75),(.4,1.),(.42,1.),(.45,1.),(.5,1.),(1.,1.),(1/3,1.5),(1.,0.)):
        base=crust(nt=nt) if nt else None
        res={}
        for de1 in np.r_[0.,20,40,60,75,82,85,120,160,200,300,400] if nt else (230.,300,400,500,600):
            p=pcrit(base,de1,s)
            if p is None: continue
            for de2 in np.geomspace(100,50000,40):
                a=build(base,[(de1,s,p),(de2,s,1)])
                for col,nm in ((4,"fast"),(5,"slow")):
                    mx,mn,b=last(a,col); r=res.setdefault(nm,[(0,),(9e9,)])
                    if mx<1.999 and mx>r[0][0]: r[0]=(round(mx,3),de1,round(de2))
                    if b<r[1][0]: r[1]=(round(b,2),de1,round(de2),round(p))
        print("s %.3f nt %.2f"%(s,nt),{k:("heaviest (M,de1,de2)",v[0],"least Lam14 (L,de1,de2,pt)",v[1]) for k,v in res.items()},flush=True)
