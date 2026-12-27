"""Our own simulation code (kaneko-test/layer.c), analysed with the definitions in Kaneko's published code
(zenodo.23091783, paper_code.zip, retard_analyze2.py): central tube r < 0.4 min(t,T-t)+0.3, time bins of 0.2, median per bin,
averaged over the sprinklings, then rms per window of 1.25 from t = 2.5, then one slope of ln rms.
We make several batches, each of Kaneko's own size, so the scatter of the batches is the statistical error of one such run.
Also: rms of single elements in the same tube, last four windows, one slope for each sprinkling.
usage: rerun.py SCRATCH nk eps sprinklings_per_batch batches [first batch]"""
import sys,os,subprocess,numpy as np
KT=os.path.join(os.path.dirname(os.path.abspath(__file__)),"../../kaneko-test"); os.chdir(KT); sys.path.insert(0,KT); from kernels import *
S=sys.argv[1]; nk,eps=float(sys.argv[2]),float(sys.argv[3]); B,NB=int(sys.argv[4]),int(sys.argv[5]); B0=int(sys.argv[6]) if len(sys.argv)>6 else 0; q=eps**.25
NM=["K5n","K5V","K7n","K7V"]; ops=S+f"/ops_{nk:g}_{eps:g}_{sys.argv[6] if len(sys.argv)>6 else 0}"
with open(ops,"w") as f:
    for nm in NM: b,a=ba(nm[:2]); f.write(" ".join([nm,repr(eps),repr(a),str(len(b)-1)]+[repr(float(x)) for x in b]+[str(int(nm[2]=="V"))])+"\n")
T=(nk*24/np.pi)**.25; edges=np.arange(0,T+1e-9,.2); mid=(edges[:-1]+edges[1:])/2; wins=np.arange(2.5,T-.5-1.2,1.25)
def one(sd):
    fn=S+f"/raw_{nk:g}_{eps:g}_{sd}"
    subprocess.run([S+"/layer","4",str(nk/eps),str(sd),ops,fn,repr(1/q)],check=True,stdout=subprocess.DEVNULL)
    d=np.loadtxt(fn,dtype=np.float64); os.remove(fn); t=d[:,0]*q; r=np.sqrt((d[:,1:4]**2).sum(1))*q; p=d[:,4:]
    tube=r<.4*np.minimum(t,T-t)+.3; i=np.digitize(t,edges)-1; M=np.full((len(mid),4),np.nan)
    for j in range(len(mid)):
        m=tube&(i==j)
        if m.sum()>=2: M[j]=np.median(p[m],0)
    el=np.array([np.sqrt((p[tube&(t>=w)&(t<w+1.25)]**2).mean(0)) for w in wins])
    return M,el
tc=wins+.625; sl=lambda y,n=0: np.array([np.polyfit(tc[-n:],np.log(y[-n:,k]),1)[0] for k in range(4)])
batch=[];single=[]
for b in range(B0,B0+NB):
    R=[one(90000+1000*b+s) for s in range(B)]; sig=np.nanmean([x[0] for x in R],0)
    batch.append(sl(np.array([np.sqrt(np.nanmean(sig[(mid>=w)&(mid<w+1.25)]**2,0)) for w in wins]))); single+=[sl(x[1],4) for x in R]
batch=np.array(batch); single=np.array(single); n=len(single)
print(f"== n_k {nk:g} eps {eps:g}: {NB} batches of {B}")
for k,nm in enumerate(NM): print(f"{nm}  Kaneko's signal: mean {batch[:,k].mean():+.3f}, scatter of a batch {batch[:,k].std(ddof=1) if NB>1 else float('nan'):.3f}, batches",np.round(batch[:,k],3).tolist(),f" | single-element rms, last 4 windows: {single[:,k].mean():+.3f} +- {single[:,k].std(ddof=1)/n**.5:.3f}, {int((single[:,k]>0).sum())} of {n} positive",flush=True)
