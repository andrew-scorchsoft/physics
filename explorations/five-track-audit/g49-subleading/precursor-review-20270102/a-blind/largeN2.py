from closed import *
from mpmath import besselk,pi,exp,sqrt,mpf
def sig(k,n): return sum(mpf(d)**n for d in range(1,k+1) if k%d==0)
k=int(sys.argv[1]);y=sys.argv[2]
for N in map(int,sys.argv[3].split(',')):
    ctx.prec=int(400+6*N+ (0)); t=time.time()
    a,b=CU(k,N,arb(y),parts=True); Y=mpf(y)
    lim=-2*sig(k,-1); cor=-4*sqrt(Y/(pi*N))*k*sig(k,-2)*exp(2*pi*k*Y)*besselk(1,2*pi*k*Y)
    tot=mpf((a+b).str(25,radius=False))
    print(k,y,N,'C^U',(a+b).str(14,radius=False),'bracket part',b.str(14,radius=False),'dI part',a.str(10,radius=False),'lim',lim,'(C-lim)/cor',(tot-lim)/cor,round(time.time()-t,1),flush=True)
