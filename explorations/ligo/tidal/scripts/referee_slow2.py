"""Referee: least Lambda(1.4) with slow conversion, first branch >=2 Msun (fast-stable), cap s."""
from referee_slow import *
from scipy.optimize import differential_evolution
def g(x,s,base,info=False):
    p=pcrit(base,max(0,x[0]),s,2.0+max(0,x[1]))
    if p is None: return 20.
    a=build(base,[(max(0,x[0]),s,p),(10**x[2],s,1)]); h0=a[len(a)-1].h0; hc=h0+np.geomspace(1e-4,1.2,90); o=seq(a,hc,12); m=o[:,0]; ok=(o[:,5]==0)&(o[:,2]>1); best=None
    for i in range(len(hc)-1):
        if ok[i] and ok[i+1] and (m[i]-1.4)*(m[i+1]-1.4)<=0:
            t=(1.4-m[i])/(m[i+1]-m[i]); L=np.exp((1-t)*np.log(o[i,2])+t*np.log(o[i+1,2]))
            if best is None or L<best[0]: best=(L,hc[i]*(1-t)+hc[i+1]*t)
    if best is None: return 10+abs(m[ok]-1.4).min() if ok.any() else 20.
    return (best,a,p) if info else np.log(best[0])
for s,nt in ((1/3,1.),(1/3,1.5),(.5,1.),(1.,1.)):
    base=crust(nt=nt); r=differential_evolution(g,[(-20,90 if s<.4 else 450),(-.1,.4),(2,4.3)],args=(s,base),popsize=10,maxiter=25,seed=1,polish=False)
    v=g(r.x,s,base,True); 
    if isinstance(v,float): print(s,nt,v); continue
    (L,h),a,p=v; o=seq(a,[h],40)[0]; print("slow s %.3f nt %.1f least Lambda(1.4) %.1f"%(s,nt,L),"M,R,L",o[:3].round(3),"counts",o[4:],"FEM omega2",omega2(a,h,300)[0],"x",r.x.round(2),"p_t %.0f"%p,flush=True)
