from sv import *
import sys
n=float(sys.argv[1]); nw,ns=int(sys.argv[2]),int(sys.argv[3]); s1,sc,L,sP=[float(x) for x in sys.argv[4].split(',')]; P=P2(nw=nw,ns=ns,n=n,Dl=8.,s0=-4.,s1=s1,kap=5.,sc=sc,L=L,sP=sP); u=P.vac(); uo=None; ao=0
for a in [float(x) for x in sys.argv[5].split(',')]:
    g=u if uo is None else u+(u-uo)*(a-a1)/(a1-ao); un,ok=P.newton(g,a,0.,hair=False,itmax=16)
    if not ok: print('fail',a); break
    uo,ao=(u,a1) if a!=float(sys.argv[5].split(',')[0]) else (None,0); u,a1=un,a
    e,V=P.qmin(u,near=(1.05*8)**2); print('qmin/qW %.6f %.6f'%tuple(np.sqrt(np.sort(e)[:2])/8),end=' '); rep(P,u,a,1.,'free')
