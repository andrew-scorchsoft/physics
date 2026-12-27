from step import *; import time
K=int(sys.argv[1]); t0=time.time(); T=32
Rr,R1=vol2(lambda x,h:fb(K,x),lambda x,h:fb(K,x),1.,T,.02,4.6)
x=np.arange(len(Rr))*.02; np.savez(f'step{K}.npz',x=x,r=Rr,r1=R1)
for a in (1,2,3,5,7,8,10,13): print(a,Rr[int(round(a/.02))])
print(time.time()-t0)
