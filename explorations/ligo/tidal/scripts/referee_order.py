"""Referee: the other order. The 1.4-Msun star has LOWER central pressure than some stable >=2 Msun star (so a later branch,
second or third, may supply the 2 Msun). 3 or 4 free jump+sound segments. usage: s nt K seed"""
import sys, warnings; warnings.filterwarnings("ignore")
from referee_search import *
s,nt,K,seed=eval(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]); base=crust(nt=nt)
def f(x,n=18,ns=8,info=False):
    a=build(base,decode(x,s)); hc,o=scan(a,ns=ns,n=n); m=o[:,0]; ok=(o[:,4]==0)&(o[:,2]>1)&(m*MS/o[:,1]<.355); ok&=np.gradient(m,hc)>-1e-6
    if not ok.any(): return 1e3
    j=np.where(ok&(m>=2.))[0]; pen=50*max(0,2-m[ok].max()); e=j[-1]+1 if len(j) else np.where(ok)[0][np.argmax(m[ok])]+1
    b=1e9
    for i in range(e-1):
        if ok[i] and ok[i+1] and (m[i]-1.4)*(m[i+1]-1.4)<=0 and m[i+1]!=m[i]: t=(1.4-m[i])/(m[i+1]-m[i]); b=min(b,(1-t)*np.log(o[i,2])+t*np.log(o[i+1,2]))
    return pen+(b if b<1e8 else 10+abs(m[ok]-1.4).min())
r=differential_evolution(lambda x:(lambda v:v if np.isfinite(v) else 1e3)(f(x)),[(-.15,1),(.3,1.6),(0,1)]*K,popsize=8,maxiter=int(os.environ.get("IT",120)),seed=seed,tol=1e-7,polish=False,mutation=(.4,1.1),recombination=.8,init="latinhypercube")
print("order",sys.argv[1:],"least Lam14 %.2f"%np.exp(f(r.x,150,16)),[tuple(round(float(z),2) for z in t) for t in decode(r.x,s)],flush=True)
