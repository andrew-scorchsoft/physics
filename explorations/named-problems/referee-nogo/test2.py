"""Smeared 2D d'Alembertian (stable average, tiny noise, U changes when points are added).
Volume-only renewal S = g^2 + g^2 * S from the exact averaged g, against the full recursion."""
import subprocess,numpy as np
from mpmath import mp,mpf,factorial
mp.dps=260; N=420
B='sim2d'
F=[factorial(n) for n in range(N+2)]
def inv(b,c=1): # coefficients (in v^n/(n!)^2) of b/(1-c b), index shift s^(n+1)
    a=[]
    for n in range(N): a.append(b[n]+c*sum(b[i]*a[n-1-i] for i in range(n)))
    return a
e=[(-1)**n/F[n] for n in range(N)]
u=[2*(e[n]-2*(e[n-1] if n else 0)+(e[n-2]/2 if n>1 else 0))*F[n]**2 for n in range(N)]
r=inv(u); rp=[r[n]/F[n]**2 for n in range(N)]
r2=[sum(rp[i]*rp[n-i] for i in range(n+1))*F[n]**2 for n in range(N)]
ev=lambda c,v:float(sum(c[n]*mpf(v)**n/F[n]**2 for n in range(N)))
print('averaged response r(v):',[round(ev(r,v),4) for v in(0,1,3,10,20,30)])
for eps,vs,R in((0.5,(2,8,20,40,80),(40000,40000,40000,30000,15000)),(0.1,(2,8,20,40,80),(20000,8000,6000,6000,2500)),(0.03,(2,8,20,35),(10000,4000,2000,1500))):
    print(f'eps={eps}  sqrt(2 eps)={ (2*eps)**.5:.3f} = small-eps rate of ln E phi^2 per l_k')
    h=[eps*x for x in r2]; S=[eps*x for x in inv(h)]
    for v,n in zip(vs,R):
        x=np.array(subprocess.run([B,'1',str(eps),str(v/eps),str(n),'11'],capture_output=True,text=True).stdout.split(),float)/eps
        q=lambda c:ev(c,v)/eps**2
        print(f'  v={v} tau={(2*v)**.5:.2f} mean/eps {x.mean():.3f}+-{x.std()/n**.5:.3f} (exact {ev(r,v):.3f}) E phi^2/eps^2 {np.mean(x*x):.3f}+-{np.std(x*x)/n**.5:.3f}  volume-only {q(S) if v<=45 else float('nan'):.3f}  median {np.median(x*x):.3f} kurt {np.mean(x**4)/np.mean(x*x)**2:.1f}',flush=True)
