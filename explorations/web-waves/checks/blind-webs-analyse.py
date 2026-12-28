"""Scatter of the field from blind-webs output; errors by bootstrap over webs."""
import numpy as np,glob,sys
names=["pulse from all sides (width ~T)","blob on the cone (width T/10)","oscillation, period 4 tau60, fixed","blob of fixed width 0.8 tau60","four oscillations in T","constant source, sharp start"]
rng=np.random.default_rng(1)
fs=sorted(glob.glob("web_*.dat"),key=lambda f:(f.split("_")[2],float(f.split("_")[1])))
for s,nm in enumerate(names):
    print("\nSource:",nm); print("   T/tau60  rho T^4   window  webs | mean rule/mean link |  sd link/|mean|    sd rule/|mean|    sd ratio rule/link (err)   sd ratio with q's set to 1 | sd link, sd rule raw")
    for f in fs:
        _,T,n0,n1=f[:-4].split("_"); T=float(T); d=np.loadtxt(f,ndmin=2)
        if len(d)<50: continue
        L,R,R0=d[:,3*s],d[:,3*s+1],d[:,3*s+2]; n=len(d)
        def st(i): return R[i].mean()/L[i].mean(),L[i].std(ddof=1)/abs(L[i].mean()),R[i].std(ddof=1)/abs(L[i].mean()),R[i].std(ddof=1)/L[i].std(ddof=1),R0[i].std(ddof=1)/L[i].std(ddof=1)
        a=st(np.arange(n)); b=np.array([st(rng.integers(0,n,n)) for _ in range(400)]).std(0)
        print("   %6.2f %10.3g  %s-%s %5d | %7.3f +- %.3f | %7.4f +- %.4f  %7.4f +- %.4f | %6.2f +- %.2f | %5.2f +- %.2f | %.4g %.4g"%(T,458.37*T**4,n0,n1,n,a[0],b[0],a[1],b[1],a[2],b[2],a[3],b[3],a[4],b[4],L.std(ddof=1),R.std(ddof=1)))
