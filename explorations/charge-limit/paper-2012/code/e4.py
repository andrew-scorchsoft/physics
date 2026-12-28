from ends3 import *
for f,q,rl in (('main_0.66',.66,None),('main_0.67',.67,None),('reddn_0.57',.57,None),('reddn_0.575',.575,None),('reddn_0.565',.565,None),('redup_0.565',.565,None),('reddn_0.56',.56,None),('redup_0.56',.56,None)):
    a=load('../out/'+f+'.txt')[-1]; r0=guess_min(q)/1.002; B=None
    for T in (5,6,7,8):
        for rr in sorted({max(rM(a[2]),r0)*c for c in (1.0005,1.002,1.005,1.01,1.02,1.04)}):
            if rr<=r0: continue
            r=newton(q,[np.log(a[0]),np.log(a[1]),rr],T,15)
            if r is None or r[1]>1e-7: continue
            c=np.abs(res(r[0],q,T,1)[3:]).max()
            if abs(r[0][0]-np.log(a[0]))>.02: continue
            if B is None or c<B[1]: B=(r[0],c,T,r[1])
        
    if B: print(f,end=' ');report(q,B[0],B[2],B[3])
    else: print(f,'none',flush=True)
