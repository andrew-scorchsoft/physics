# Longer repeat of part (1) of jump.py with new seeds (the first run was 2.5 sigma off at gap 0, eps 0.25)
import sys,io,contextlib
src=open('jump.py').read().split('T1,T2=1.3,1.5')[0]; exec(src)
from multiprocessing import Pool
def job(a): 
    np.random.seed(0); return a,sim(1.3,1.5,a[0],a[1],a[2],a[3])
J=[(g,e,n,s) for (g,e,n) in [(0.,.25,300000),(0.,.5,1500000),(1.,.25,100000)] for s in (11,12,13,14)]
if __name__=="__main__":
    with Pool(4) as p: res=p.map(job,J,chunksize=1)
    for k in range(0,len(J),4):
        v=[r[1] for r in res[k:k+4]]; w=np.array([1/x[1]**2 for x in v]); mu=(w*[x[0] for x in v]).sum()/w.sum()
        print("gap",J[k][0],"eps",J[k][1],"parts",[round(x[0],4) for x in v],"mean %.4f +- %.4f"%(mu,w.sum()**-.5))
    print("integral: gap 0 -0.2039(4), gap 1 0.0791(3)")
