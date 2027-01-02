from closedSU import *
import kernel
ctx.prec=500
for k in (1,2,3,4):
  for N in (2,3,4):
    for y in ('0.1','0.5','1','2','5'):
        c=Cr(k,N,y); w=[(arb(-1)/N)**r for r in range(N+1)]
        su=(sum((a*b for a,b in zip(c,w)),acb(0))/sum(w,arb(0))).real
        print(f"| {k} | {N} | {y} | {c[0].real.str(16,radius=False)} | {su.str(16,radius=False)} |",flush=True)
