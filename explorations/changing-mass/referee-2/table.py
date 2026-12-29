# Table of errors against the PDE solve. Columns: rms and median |error|; ratio to the local size of the true wave.
import numpy as np, glob, os, sys
D=sys.argv[1]; names={'A':'step at rest, wall in the middle','B':'step at rest, wall at 0.15 tau','C':'step, interval moving at 0.6c','D':'slow in space, tanh((x-5)/20)','E':'slow in time, up and down, period 40','P':"step at rest, wall at 0.3 (builder's case)",'F':'uniform'}
print("rho=density. size = rms of the true wave over the last 7 time units before the end point. n = webs (chain and M / X).")
print("%-38s %3s %3s %9s %8s | %19s | %19s | %19s | %19s | %s"%("case","tau","rho","true","size","chain rms  median","X rms  median","M rms  median","M without envelope","n; mean error of X, M"))
for c in 'ABCDEP':
  for t in (20,40,80):
    for r in (1,4):
      rows=[];head=None
      for f in sorted(glob.glob(f"{D}/{c}-{t}-{r}*.txt")):
        L=open(f).read().splitlines(); head=L[0].split() if L else head
        rows+=[[float(y) for y in l.split()] for l in L[1:] if len(l.split())==8]
      if not rows: continue
      d=np.array(rows); G=float(head[8]); size=float(head[14])
      if os.environ.get('DBG'): print(head)
      s=[]
      for k in (1,2,3,4):
        e=d[:,k]-G; e=e[np.isfinite(e)]; s.append(("%9.3g %9.3g"%(np.sqrt((e**2).mean()),np.median(abs(e)))) if len(e) else "        -         -")
      X=d[:,2];X=X[np.isfinite(X)];M=d[:,3];M=M[np.isfinite(M)]
      mm=lambda x:"%.2g+-%.1g"%(x.mean()-G,x.std()/len(x)**.5) if len(x) else "-"
      print("%-38s %3d %3d %9.5f %8.5f | %s | n %d/%d; %s, %s; ranks moved by at most %g"%(names[c],t,r,G,size," | ".join(s),len(d),len(X),mm(X),mm(M),d[:,6].max()))
