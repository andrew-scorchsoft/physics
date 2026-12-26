"""Referee: does claim 1's floor survive slow conversion? Any mass; one or two jumps inside a self-bound star, sound s."""
from referee_slow import *
from scipy.optimize import differential_evolution
def g(x,s,K,info=False):
    segs=[(100.,s,100*10**x[0])]+[(100*10**x[1+2*i],s,100*10**x[2+2*i]) for i in range(K)]
    a=build(None,segs); h0=a[len(a)-1].h0; hc=h0+np.geomspace(1e-4,1.5,60); o=seq(a,hc,12 if not info else 30)
    ok=(o[:,5]==0)&(o[:,2]>.05); 
    if not ok.any(): return 20.
    i=np.argmin(np.where(ok,o[:,2],1e9)); 
    return np.log(o[i,2]) if not info else (o[i],hc[i],a,segs)
for s in (1/3,1.):
    for K in (1,2):
        r=differential_evolution(g,[(-2.5,2)]+[(-2,3),(-2,2.5)]*K,args=(s,K),popsize=12,maxiter=60,seed=1,polish=False)
        o,h,a,segs=g(r.x,s,K,True); print("s %.3f jumps %d"%(s,K),"least Lambda any mass, slow:",round(float(o[2]),3),"C",round(o[0]*MS/o[1],4),"fast count",o[4],"omega2 FEM",omega2(a,h,250)[0],[tuple(round(float(z),1) for z in t) for t in segs],flush=True)
