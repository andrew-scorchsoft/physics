# re-solve a saved n=8 hole at higher N and/or different corner size
import sys; ARG=sys.argv[1:]; sys.argv=['x']
from thc import *
G0,q0,a0,z0=load(ARG[0])
for spec in ARG[1:]:
    N,s,psm=spec.split(','); N=int(N); s=float(s); P=auto(G0.R,N); P.update(s2=-s,s3=s,psm=float(psm),cbl=[s,1.4,2.4,3.6,5.,7.]); t=time.time(); G=build(**P)
    q={nm:evalpts(G0,q0,e) for nm,e in G.els.items()}; q,a,zh,ok=newton(G,q,a0,z0,verbose=0,maxit=16,cap=.5)
    if not ok: print(spec,'fail',flush=True); continue
    save(G,q,a,zh,f'r_R{G.R:g}_N{N}_{s:g}.pkl'); X=G.xi(q); m=max(X,key=X.get); x,fb,xb=xc(G,q,8.); print(f'R={G.R:g} {spec} a={a:.6f} xi={X[m]:.1e}@{m} x_BF={xb:.6f} x_c={x} gap={xb-x:.6f} t={time.time()-t:.0f}',flush=True)
