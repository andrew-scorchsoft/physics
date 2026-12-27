# exact series for m = rhat^2 + eps rhat^2*rhat^2+... (arb), minimum location by scan + local growth
from ser import *; from scipy.special import ive; import sys
K=int(sys.argv[1]); N=5000; ctx.prec=16000; ctx.cap=N+2; t0=time.time()
f,C=series(K,N); r=resolv(f,C); q2=(arb_poly(r)*arb_poly(r)).coeffs()[:N]
for eps in (fmpq(1,100),fmpq(3,100),fmpq(1,10),fmpq(3,10)):
    P=arb_poly(resolv(q2,C,arb(eps)))
    xs=np.arange(1,451)/50.; v=[float(z.mid()) for z in P.evaluate([arb(float(y))**4 for y in xs])]
    v=np.array(v); dm=np.diff(v); mins=[(round(float(xs[i+1]),2),float('%.4g'%v[i+1])) for i in range(len(dm)-1) if dm[i]<0<=dm[i+1]]
    print(K,eps,'min',mins,'m(8)=%.8g m(9)=%.8g'%(v[399],v[449]),'t%.0f'%(time.time()-t0),flush=True)
