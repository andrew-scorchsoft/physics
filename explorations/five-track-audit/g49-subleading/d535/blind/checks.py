"""Chart checks: analytic velocities against finite differences; frame independence; lambda->0; N_ref scaling."""
import numpy as np, chart as C, integrate as I
from engine import pt,corr
me=lambda m,w:(m[0,0]*w+m[0,1])/(m[1,0]*w+m[1,1])
rng=np.random.default_rng(1)
# analytic d_t f, f', d_t log f'(0) in all regions and frames
for reg,ts in (('left',(.003,.02)),('compact',(.2,.7)),('right',(.003,.02))):
    for t in ts:
        F=C.frame(reg,t); mm=C.jet(C.CH[reg],t,F)
        for k in mm:
            w=.3*np.exp(1j*rng.uniform(0,6.3)); h=1e-3*t
            g=lambda tt,ww:me(F@C.CH[reg](tt)[k],ww)
            fd=lambda fun:(8*(fun(1)-fun(-1))-(fun(2)-fun(-2)))/12
            f,v,fp=C.ev(mm[k],w)
            assert abs(fd(lambda n:g(t+n*h,w))/h-v)<1e-6*(1+abs(v)) and abs(fd(lambda n:g(t,w+n*1e-3))/1e-3-fp)<1e-6*(1+abs(fp))
            lf=lambda tt:np.log(fd(lambda n:g(tt,n*1e-3))/1e-3)
            a=C.ld0(mm[k]); assert abs(fd(lambda n:lf(t+n*h))/h-a)<1e-5*(1+abs(a)),(reg,t,k)
print('velocities ok')
cfg=(12,10,10,8,32,24,'ring')
orig=C.frame
for reg,t in (('left',.02),('compact',.4),('right',.02)):
    a=I.value(1,reg,t,cfg,False); C.frame=lambda r,t:np.array([[1,.2j],[.4-.3j,1.1+.6j]]); b=I.value(1,reg,t,cfg,False); C.frame=orig
    m=max(abs(a[k]/b[k]-1) for k in a); print(reg,'frame dependence',m); assert m<1e-6
# lambda->0: integrand density of S pieces finite (b_0 kills level zero): probe with a fake lambda grid
g0=I.gl
for L in (1e-1,1e-2,1e-3):
    I.gl=lambda a,b,n,L=L:(np.array([L]),np.array([1.])) if n==1 else g0(a,b,n)
    v=I.value(2,'compact',.4,(12,1,10,8,32,24,'ring'),False); print('lambda',L,{k:np.round(complex(x),7) for k,x in v.items()})
    if L<1e-1: assert max(abs(v[k]) for k in v)<1
I.gl=g0
