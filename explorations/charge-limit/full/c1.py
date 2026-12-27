from hair import *
import sys
nw,ns,s0,s1,kap=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]),float(sys.argv[5])
P=Prob(nw=nw,ns=ns,s0=s0,s1=s1,n=2.,ir='D',kap=kap); u=P.vac(); t=time.time()
for a in [float(x) for x in sys.argv[6].split(',')]:
    u,ok=P.newton(u,a,0.,hair=False,tol=1e-8); rep(P,a,0.,u,ok,'nw%d ns%d k%g t%.0f'%(nw,ns,kap,time.time()-t))
