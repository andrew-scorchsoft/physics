from deep import *
# convergence at fixed (De,q,a), proper-distance gauge, and tidal coefficient c=lambda^2 R_kk on axis
def sol(De,q,a,N,kap):
    s=P(N,De,kap); o=deep(s,q,30.,amax=a,log=False,ret=True); X=min(o,key=lambda d:abs(d['a']-a))['X']; r=s.newton(X,q,a,itmax=40); return s,r[0]
for De,q,a in ((2,2.,1.),(2,2.,10.),(2,1.6,2.),(4,4.,3.),(6,6.,1.1)):
    for N in (20,30,40,60,80):
        try:
            s,X=sol(De,q,a,N,3 if N>=40 else 2); d=s.diag(X,q); U=X.reshape(5,-1); c=4*q*q*d['phi0']**2*U[3][0]**2*np.exp(-U[0][0]+U[1][0])
            print('De',De,'q/qW %.2f'%(q/De),'a',a,'N',N,'Phi0 %.9f vev %.7g Kax %.5f zz %.1e sz %.1e c=lam^2 R_kk %.6f'%(d['phi0'],d['vevr'],d['Kax'],d['zz'],d['sz'],c),flush=True)
        except Exception as e: print(De,q,a,N,'no solution at this N',repr(e)[:60])
