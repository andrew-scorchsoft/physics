from ends3 import *
import time
def fast(f,q,rs0,Ts):
    a=load('../out/'+f+'.txt')[-1]; 
    for T in Ts:
        r=newton(q,[np.log(a[0]),np.log(a[1]),rs0],T,12)
        if r and r[1]<1e-7: print(f,end=' ');report(q,r[0],T,r[1])
        else: print(f,T,'no',None if r is None else r[1],flush=True)
