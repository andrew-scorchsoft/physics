"""Referee's structured attack on claim 3. Everything up to the first 2-Msun star is free (2 jump+sound segments above n_t),
then everything denser is free (3 more). Goal: a disconnected stable stretch, at higher central pressure than a stable
2-Msun star, that contains M=1.4. Score = distance of that stretch from 1.4 (0 or more = found).
usage: referee_struct.py s nt psat_factor seed [fast|slow]"""
import sys, warnings; warnings.filterwarnings("ignore")
from referee_search import *
def evalx(x,s,base,col=4,n=60,fine=False):
    seg1=[(0. if x[0]<0 else 10**(2.7*x[0])-1, s*min(1,max(.02,x[1])), 10**(-.5+3*x[2])),
          (0. if x[3]<0 else 10**(2.7*x[3])-1, s*min(1,max(.02,x[4])), 1.)]
    a=build(base,seg1); lo=a[len(a)-2].h0; hb=a[len(a)-1].h0
    hc=np.unique(np.r_[lo+(hb-lo)*np.linspace(.02,.999,14),hb+np.linspace(1e-3,1.,50)]); o=seq(a,hc,8); m=o[:,0]; ok=(o[:,4]==0)
    mm=np.nanmax(np.where(ok,m,0))
    if not mm>=2.0: return 5+(2-mm)*10,None
    i=np.argmax(ok&(m>=2.0)); 
    if i==0 or hc[i]<=hb: return 9.,None         # 2 Msun reached inside segment 1: covered by other seeds
    h=np.interp(2.0,m[i-1:i+1],hc[i-1:i+1]) if m[i-1]<2 else hc[i]; q=a[len(a)-1]; k=1+1/seg1[1][1]
    pt=max((q.c*np.exp(k*(h-hb))-q.c)/k/MEV*(1+max(0,x[5])),1e-3)
    seg2=[(10**(1+3.7*max(0,x[6])),s*min(1,max(.02,x[7])),pt*10**(-2+4*x[8])),
          (0. if x[9]<0 else 10**(4*x[9])-1,s*min(1,max(.02,x[10])),pt*10**(-2+4*x[11])),
          (0. if x[12]<0 else 10**(4*x[12])-1,s*min(1,max(.02,x[13])),1.)]
    segs=[seg1[0],(seg1[1][0],seg1[1][1],pt)]+seg2; a=build(base,segs); hh=[q.h0 for q in a][-3:]+[a[len(a)-1].h0+1.]
    N=4 if fine else 1
    hc=np.unique(np.concatenate([u+(v-u)*np.linspace(1e-3,1,22*N)**2 for u,v in zip(hh[:-1],hh[1:])])); o=seq(a,hc,8*(2 if fine else 1)); m=o[:,0]
    ok=(o[:,col]==0)&(m*MS/o[:,1]<.355); g=np.gradient(np.log(m),np.log(hc))
    if col==4: ok&=(g>0)
    # stretches after a break
    best=None; br=False; j=0; L=len(hc)
    while j<L:
        if not ok[j]: br=True; j+=1; continue
        k=j
        while k+1<L and ok[k+1]: k+=1
        if (br or col==5) and k>j:
            sc=min(m[j:k+1].max()-1.4,1.4-m[j:k+1].min())
            if best is None or sc>best[0]:
                w=np.argsort(m[j:k+1]); best=(sc,float(np.exp(np.interp(1.4,m[j:k+1][w],np.log(o[j:k+1,2][w])))),m[j:k+1].min(),m[j:k+1].max())
        j=k+1
    if best is None:
        return 3-min(1.5,np.nanmax(g[2:]) if np.isfinite(g[2:]).any() else -9) if not col==5 else 3.,segs
    return -best[0],(segs,best)
if __name__=="__main__":
    s=eval(sys.argv[1]);nt=float(sys.argv[2]);pf=float(sys.argv[3]);seed=int(sys.argv[4]);col=5 if sys.argv[5:]==["slow"] else 4
    base=crust(34.384+np.log10(pf),3.005,nt)
    f=lambda x: (lambda v: v if np.isfinite(v) else 20.)(evalx(x,s,base,col)[0])
    bd=[(-.3,1),(.5,1.5),(0,1),(-.3,1),(.5,1.5),(-.3,.5),(0,1),(.3,1.6),(0,1),(-.5,1),(.3,1.6),(0,1),(-.5,1),(.3,1.6)]
    r=differential_evolution(f,bd,popsize=8,maxiter=int(os.environ.get("IT",120)),seed=seed,tol=1e-6,polish=False,mutation=(.4,1.1),recombination=.8)
    v,info=evalx(r.x,s,base,col,fine=True)
    print("struct",sys.argv[1:],"psat %.2f"%(base[2]/MEV),"score",round(-v,3),"(Lam14,Mmin,Mmax of later branch)",None if v>2.5 or info is None else np.round(info[1][1:],3),"segs",[tuple(round(float(z),2) for z in t) for t in (info[0] if isinstance(info,tuple) else info or [])],"nfev",r.nfev,flush=True)
