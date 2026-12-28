# vary the profile power at fixed R on the refined grid, and find x_c each time
import sys; ARG=sys.argv[1:]; sys.argv=['x']
import hv; from hv import *
PW=[4.]; f=lambda zh:(lambda r: zh*(1+(zh*r)**2)**-PW[0]); hv.muz=f
from thc import *
hv.muz=f; hv.newton.__globals__['muz']=f; hv.Grid.step.__globals__['muz']=f
G,q,a,zh=load(ARG[0]); hist=[]
for n in map(float,ARG[1:]):
    PW[0]=n/2
    if len(hist)>1: (n1,a1,z1),(n2_,a2,z2)=hist[-2:]; t=(n-n2_)/(n2_-n1); a0,z0=a2+t*(a2-a1),z2+t*(z2-z1)
    else: a0,z0=a,zh
    q1,a1,z1,ok=newton(G,q,a0,z0,verbose=0,maxit=18,cap=.5)
    if not ok: print('fail',n); break
    q,a,zh=q1,a1,z1; hist.append((n,a,zh)); save(G,q,a,zh,f'v_R{G.R:g}_n{n:g}.pkl'); X=G.xi(q); x,fb,xb=xc(G,q,8.)
    print(f'n={n:g} R={G.R:g} a={a:.5f} zh={zh:.4f} xi={max(X.values()):.1e} x_BF={xb:.6f} lam(BF)={fb:+.4f} x_c={x}',flush=True)
