from hair import *
P=Prob(nw=28,ns=76,s0=-4,s1=6,n=8.,ir='D',kap=6.,sc=.8,L=1.); u=P.vac()
for a in (4.,6.,6.27,6.4,7.,7.5,7.8,7.9,7.97,8.05,8.1,8.2,8.4):
    u,ok=P.newton(u,a,0.,hair=False,tol=1e-8,itmax=15)
    e,V=P.scalar_eig(u,k=2,irb='D'); rep(P,a,np.sort(e.real)[0],u,ok,'(q=qmin)')
    if not ok: break
