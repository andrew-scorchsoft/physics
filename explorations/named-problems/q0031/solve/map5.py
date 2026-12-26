import numpy as np
from gnum import *; from family import solve
ys=np.concatenate([np.geomspace(.03,.6,80),np.linspace(.62,14,900)]); B=cutbasis(5,ys)
if __name__=="__main__":
    b,a=solve(3,{}); g=float(a)+np.array([float(x) for x in b])@B[:4]; print("L3 (end phase-start phase)/pi",wind(g), g[0],g[-1])
    import sys
    lo4,hi4,lo5,hi5,n=[float(x) for x in sys.argv[1:6]]; n=int(n)
    b0,a0=map(lambda t:t,solve(5,{4:0,5:0})); u4=np.array([float(x)-float(y) for x,y in zip(solve(5,{4:1,5:0})[0],b0)]); u5=np.array([float(x)-float(y) for x,y in zip(solve(5,{4:0,5:1})[0],b0)])
    b0=np.array([float(x) for x in b0]); best=[]
    for b4 in np.linspace(lo4,hi4,n):
        row=""
        for b5 in np.linspace(lo5,hi5,n):
            b=b0+b4*u4+b5*u5; al=-4-b4/64-b5*31/640; g=al+b@B; W=wind(g); m=(abs(g)/np.minimum(ys**2,1)).min()
            row+="%2d"%round(W+ (0 if al<0 else 0)) ; best.append((m if abs(W-best0)<.3 else 0,b4,b5)) if (best0:=1) else 0
        print("%7.1f"%b4,row)
