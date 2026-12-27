"""Our own runs in Kaneko's set-up. usage: sim.py nk eps seeds... (KZ_CACHE = scratch folder holding the compiled layer.c as "layer")   n = interval-count weights, V = true-volume weights.
Signal = median of phi over the central tube r<rho per time bin dt (his figure caption speaks of the median signal in time bins of a central tube).
Reported per window of 1.25: rms of that signal, and rms and median |phi| of single elements in the tube."""
import sys,os,subprocess,numpy as np; from kernels import *
K=os.environ["KZ_CACHE"]; nk,eps=float(sys.argv[1]),float(sys.argv[2]); q=eps**.25; NM=[k+m for k in A for m in "nV"]
with open(K+f"/ops_{eps:g}","w") as f:
    for nm in NM: b,a=ba(nm[:2]); f.write(" ".join([nm,repr(eps),repr(a),str(len(b)-1)]+[repr(float(x)) for x in b]+[str(int(nm[2]=="V"))])+"\n")
RHO,DT=1.5,.125; res=[]
for sd in sys.argv[3:]:
    fn=K+f"/raw_{nk:g}_{eps:g}_{sd}.npy"
    if not os.path.exists(fn):
        subprocess.run([K+"/layer","4",str(nk/eps),sd,K+f"/ops_{eps:g}",fn+".txt",repr(1/q)],check=True,stdout=subprocess.DEVNULL)
        np.save(fn,np.loadtxt(fn+".txt",dtype=np.float32)); os.remove(fn+".txt")
    d=np.load(fn); t=d[:,0]*q; r=np.sqrt((d[:,1:4]**2).sum(1))*q; T=(nk*24/np.pi)**.25; tube=r<RHO; out=[]
    for c in np.arange(1.875,T-.6,1.25):
        w=tube&(t>=c-.625)&(t<c+.625); b=((t-(c-.625))/DT).astype(int); p=d[:,4:]
        med=np.array([np.median(p[w&(b==j)],0) for j in range(10) if (w&(b==j)).sum()>0])
        out.append(np.stack([np.sqrt((med**2).mean(0)),np.sqrt((p[w]**2).mean(0)),np.median(abs(p[w]),0)]))
    res.append(out)
R=np.array(res); cs=np.arange(1.875,T-.6,1.25); print(f"== n_k {nk:g} eps {eps:g} sprinklings {len(res)} (tube r<{RHO}, bin {DT})")
for i,nm in enumerate(NM):
    print(nm); 
    for j,lab in enumerate(("median-signal rms","element rms","median |phi|")):
        g=np.exp(np.log(R[:,:,j,i]).mean(0)); sl=[np.polyfit(cs[1:],np.log(x[1:,j,i]),1)[0] for x in R]; sl2=[np.polyfit(cs[-4:],np.log(x[-4:,j,i]),1)[0] for x in R]
        print("  %-18s"%lab," ".join("%.2e"%x for x in g)," slope %+.3f+-%.3f  last 4 windows %+.3f+-%.3f"%(np.mean(sl),np.std(sl),np.mean(sl2),np.std(sl2)))
