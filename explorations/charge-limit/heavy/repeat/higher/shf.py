from thr import *
import glob
from scipy.optimize import least_squares
# r_lim - r = C nu0^2/sinh^2(nu0 (L+b)), nu0 = nu(r_lim) from the near-horizon formula (not fitted); -> C/(L+b)^2 at threshold
def S(n2,x):
    n2=float(n2); 
    if abs(n2)<1e-9: return 1/x**2
    return n2/np.sinh(np.sqrt(n2)*x)**2 if n2>0 else -n2/np.sin(np.minimum(np.sqrt(-n2)*x,3.1))**2
for t in sys.argv[1:]:
    fs=sorted(sum([glob.glob('s_%s_*.npz'%x) for x in t.split(',')],[])); G=[]
    for f in fs[-12:]:
        g=flat(f)
        if not G or g['lmin']<.8*G[-1]['lmin']: G.append(g)
    L=-np.log([g['lmin'] for g in G]); r=np.array([g['r'] for g in G]); a=np.array([g['a'] for g in G]); D=G[0]['Dl']; q2=(G[0]['q']*D)**2
    for n in (4,5,6,8,10):
        if n>len(r): continue
        best=None
        for b0 in (1.,4.,-3.):
            for r0 in (r[-1]+.0005,r[-1]+.01,r[-1]+.04):
                try: s=least_squares(lambda p:(p[0]-p[1]*S(nu2(D,q2,p[0]),L[-n:]+p[2])-r[-n:])/1e-5,(r0,20.,b0),x_scale=(.01,10.,1.),max_nfev=2000)
                except Exception: continue
                if best is None or s.cost<best.cost: best=s
        p=best.x; h=S(nu2(D,q2,p[0]),L[-n:]+p[2]); ca=np.polyfit(h,a[-n:],1); print('%s last %d (lmin %.0e): r_lim %.5f nu2 %+.4f C %.1f b %.2f rms r %.1e | a_lim %.4f rms %.1e'%(t,n,G[-1]['lmin'],p[0],nu2(D,q2,p[0]),p[1],p[2],np.sqrt(np.mean(best.fun**2))*1e-5,ca[1],np.std(np.polyval(ca,h)-a[-n:])),flush=True)
