"""Referee: smallest s for which a second branch contains 1.4 Msun, after a first branch (sound s from n_t on, no early jump)
that stops at 2.0 Msun. The jump size is scanned; the first rise of M after the fall must span 1.4 with no unstable mode."""
import sys, warnings; warnings.filterwarnings("ignore")
from referee_two import *
def branch(a,n=300,ns=12):
    h0=a[len(a)-1].h0; hc=h0+np.geomspace(1e-2,1.2,n); o=seq(a,hc,ns); m=o[:,0]; up=np.r_[np.diff(m)>0,False]&(o[:,4]==0)
    k=np.where(up)[0]
    if len(k)==0: return None
    i=k[0]; j=i
    while j<n-1 and up[j]: j+=1
    return m[i],m[j],o[j,2]
def ok(base,s,M0=2.0,M=1.4,n=400):
    p=pcrit(base,0.,s,M0)
    if p is None: return None
    ds=np.geomspace(300,1500,60); prev=None
    for d in ds:                       # the branch must exist at neighbouring jumps whose tops straddle M
        b=branch(build(base,[(0.,s,p),(d,s,1)]),n)
        if b and prev and prev[1]>=M>=b[1]: return p,d,b[0],b[1],b[2]
        prev=b
    return None
if __name__=="__main__":
    for nt,pf in ((1.,1.),(1.,.6),(1.,1.5),(1.,2.2),(.9,1.),(.9,2.2),(.75,1.),(1.5,1.),(2.,1.)):
        try: base=crust(34.384+np.log10(pf),3.005,nt)
        except ValueError: print(nt,pf,"no join"); continue
        lo,hi=.28,1.
        for _ in range(9):
            m=(lo+hi)/2
            if ok(base,m): hi=m
            else: lo=m
        print("nt %.2f p at saturation x%.1f (p_t0=%.2f MeV/fm3)"%(nt,pf,base[2]/MEV),"critical s %.3f"%hi,"p_t %.1f jump %.0f branch %.4f-%.4f Msun, Lambda at top %.1f"%ok(base,hi),flush=True)
    # narrow branches below the authors' critical caps, at high resolution, with the finite-element frequency as a second test
    from referee_slow import omega2_fast
    for nt,s in ((1.,.40),(1.,.405),(1.5,.60)):
        base=crust(nt=nt); p=pcrit(base,0.,s); hit=None
        for d in np.geomspace(450,1100,150):
            b=branch(build(base,[(0.,s,p),(d,s,1)]),400)
            if b and b[0]<=1.4<=b[1]: hit=d; break
        if hit is None: print(nt,s,"none at 1.4 on this jump grid"); continue
        a=build(base,[(0.,s,p),(hit,s,1)]); h0=a[len(a)-1].h0; hc=h0+np.linspace(.03,1.,4000); o=seq(a,hc,30); m=o[:,0]; g=np.diff(m)>0; i=j=np.where(g)[0][0]
        while g[j]: j+=1
        w=j-i; print("nt",nt,"s",s,"jump %.0f: M rises %.4f->%.4f, Lambda %.1f->%.1f"%(hit,m[i],m[j],o[i,2],o[j,2]),"unstable modes mid-branch",o[(i+j)//2,4],"FEM omega2 before/mid/after",["%.1e"%omega2_fast(a,hc[k],500) for k in (i-w,(i+j)//2,j+w)],flush=True)
