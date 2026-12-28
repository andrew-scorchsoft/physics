from ad import *
n=float(sys.argv[1]); a1=float(sys.argv[2]); tag=sys.argv[3]; opt=opts(sys.argv[4]); s1=opt.pop('s1',8.)
P=P2(Dl=2.,n=n,nw=24,ns=68,s0=-4.,s1=s1,kap=5.,sc=.4,L=.9); u=P.vac(); P.c7=1.
for a in (a1*.5,a1*.8,a1*.9,a1): u0=u; u,ok=P.newton(u,a,0.,hair=False); rep(P,u,a,0.,str(ok)); P.setref(u)
u0,ok=P.newton(u,a1*.995,0.,hair=False); print(ok)
track(P,(a1*.995,u0),(a1,u),0.,.03,tag,**opt)
