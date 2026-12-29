# rms error divided by local rms of the true wave, with standard errors (bootstrap)
import numpy as np, glob, sys
rng=np.random.default_rng(1)
for c in 'ABCPDE':
  for t in (20,40,80):
    for r in (1,4):
      R=[];h=None
      for f in sorted(glob.glob(f"{sys.argv[1]}/{c}-{t}-{r}*.txt")):
        L=open(f).read().splitlines(); h=L[0].split(); R+=[[float(y) for y in l.split()] for l in L[1:] if len(l.split())==8]
      if not R: continue
      d=np.array(R); G=float(h[8]); s=float(h[14]); o=[]
      for k in (1,2,3,4):
        e=d[:,k]-G; e=e[np.isfinite(e)]
        if len(e)<3: o.append("-"); continue
        b=[np.sqrt((rng.choice(e,len(e))**2).mean()) for _ in range(400)]
        o.append("%.3g+-%.1g (ratio %.2g, median %.2g)"%(np.sqrt((e**2).mean()),np.std(b),np.sqrt((e**2).mean())/s,np.median(abs(e))/s))
      print(c,t,r,"size %.4g"%s,"| chain",o[0],"| X",o[1],"| M",o[2],"| M no env",o[3])
