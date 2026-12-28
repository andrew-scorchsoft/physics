from sphd import *
from t2d import family,qfold
import sys
Del=float(sys.argv[1]);N=int(sys.argv[2]);q0s=float(sys.argv[3])
mus=np.array([float(x) for x in sys.argv[4].split(',')])
for al in [float(x) for x in sys.argv[5].split(',')]:
    q0=q0s*(1+al**2)**.25*Del if q0s>0 else -q0s*Del
    s=S(N,1.,al)
    try: r,mm=family(s,Del,q0,list(mus))
    except Exception as e: print(al,'fail',e);continue
    res=[]
    for m in mus:
        if m in r:
            f=qfold(s,Del,q0,m,r[m])
            if f and f[1]>0: res.append((m,f[0],f[2]['D0'],f[2]['N0'],f[2]['ratio']))
    if not res: print(al,'none reached',mm);continue
    k=max(range(len(res)),key=lambda i:res[i][1]);b=res[k]
    print('Del %g al %.2f peak q/Del %.4f at mu %.2f (reached %.2f)  /sqrt(1+al^2)= %.4f  D0 %.3f N0 %.3f'%(Del,al,b[1]/Del,b[0],mm,b[1]/Del/np.sqrt(1+al*al),b[2],b[3]),' | ',' '.join('%.2f:%.3f'%(x[0],x[1]/Del) for x in res),flush=True)
