import sys;sys.path.insert(0,'code')
import numpy as np,glob
from form import allK
from scipy.interpolate import CubicSpline
fs=sorted(glob.glob('m_20_64_*.npz'),reverse=True);D=[np.load(f) for f in fs];qs=np.array([float(d['q'])/2 for d in D]);y=D[0]['y'];o=np.argsort(qs)
x,k=np.loadtxt('pub_v3.txt').T;x=x[1:];l=np.log(k)[1:]
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): from kinks import seg
G=np.array([allK(d['s'],4,4,2.)['ty'] for d in D]);sp=CubicSpline(qs[o],np.log(G[o]))
print('slope-only test: y_i from slope; j=(300/pi) asin sqrt(y_i) should be integer if N=150')
for s in seg:
    xm=x[s].mean()
    if xm<qs.min(): continue
    c=np.polyfit(x[s]-xm,l[s],2 if len(s)>3 else 1);f=sp(xm);d=sp(xm,1);w=abs(y-y[f.argmax()])<.03;i=np.where(w)[0][np.argmin(abs(d[w]-c[-2]))]
    print('q %.5f y_i %.4f ypk %.4f j %.2f value ratio-1 %.5f'%(xm,y[i],y[f.argmax()],300/np.pi*np.arcsin(np.sqrt(y[i])),np.expm1(f[i]-c[-1])))
# N scan with all pts in range
m=x>=qs.min()-1e-9;F=np.exp(sp(x[m]));R=[]
for N in range(20,320):
    g=np.sin(np.pi*np.arange(N+1)/2/N)**2;g=g[(g>y[0])&(g<y[-1])];e=np.array([np.interp(g,y,v).max() for v in F])/np.exp(l[m])-1;R.append((np.sqrt((e**2).mean()),abs(e).max(),N))
R.sort();print(m.sum(),'points; best N:',[(n,round(a,5),round(b,5)) for a,b,n in R[:5]],'continuous max rms',np.sqrt(((F.max(1)/np.exp(l[m])-1)**2).mean()))
for q in(1.,.99,.98,.97,.96):
    if q>=qs.min(): i=np.argmin(abs(qs-q)); s=D[i]['s'];T=allK(s,-2,2);print(q,'true',{a:round(float(b.max()),1) for a,b in T.items()},'mix',round(G[i].max(),1),'pub',round(float(np.interp(q,x,np.exp(l))),1),'2Ric^2-R^2/3 max',round(max(T['true']-( T['true']-0)*0),1))
