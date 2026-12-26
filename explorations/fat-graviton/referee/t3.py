from fg import *
from scipy.interpolate import PchipInterpolator
def lim(Ls,c,c0):
    b=min(c0,c.min()); out=[]
    for r in (2.71,3.84,6.17):
        y=c-b; i=int(np.argmin(c)) if c.min()<c0 else 0
        j=[n for n in range(i,len(Ls)-1) if y[n]<=r<y[n+1]]
        out.append(np.exp(np.interp(np.sqrt(r),np.sqrt(np.maximum(y[j[0]:j[0]+2],0)),np.log(Ls[j[0]:j[0]+2])))*1e3 if j else np.nan)
    return np.array(out)
Ls=np.arange(50,136,5)/1e3; tb=[T(fat_tab(L)) for L in Ls]
c0=solve()[0]; c=np.array([solve(t)[0] for t in tb]); print("B scan",dict(zip((Ls*1e3).round(),(c-c0).round(2))),"limits 2.71/3.84/6.17",lim(Ls,c,c0).round(1))
LC=np.arange(40,131,6)/1e3
def lit(L):
    x,w=np.polynomial.legendre.leggauss(16);u=(x+1)/2; l=u*L/(.914*3);k=l>.0015; return yuk_tab(l[k],-w[k]/2)
cc=np.array([solve(T(lit(L)))[0] for L in LC]); print("literal exp(-3x): limits",lim(LC,cc,c0).round(1))
# thesis alpha95 values: what chi2 rise do they sit at?
for lam,ap,am in ((.01,3990,-520),(.02,26.3,-4.02),(.04,1.06,-.226),(.1,.0813,-.0365)):
    t=T(yuk_tab([lam],[1])); best=solve(t,free=True)[0]
    r=[]
    for a in (ap,am):
        ta=T(a*yuk_tab([lam],[1])); r.append(solve(ta)[0]-best)
    print("range",lam,"rise at +a95 %.2f, at -a95 %.2f"%tuple(r),"best-Newton",round(c0-best,2))
# fake Newton data for B
p=solve()[1]; base=p[1]*NEW.at(F.S+p[0],p[2],F.ERAS[ERA]); rng=np.random.default_rng(1); sg=np.sqrt(F.D["dN"]**2+0)
Li=Ls[4::2]; ti=tb[4::2]; o=[]
import time;t0=time.time()
while time.time()-t0<60 and len(o)<60:
    N=base+rng.normal(size=sg.shape)*sg; a=solve(N=N)[0]; o.append(lim(Li,np.array([solve(t,N=N)[0] for t in ti]),a))
o=np.array(o); print(len(o),"fakes: median limits",np.nanmedian(o,0).round(1),"16-84% at 6.17",np.nanpercentile(o[:,2],[2.5,16,84,97.5]).round(1),"frac<=91.2",np.mean(o[:,2]<=91.2))
