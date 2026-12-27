import json,sys,numpy as np
for t in sys.argv[1:]:
    try: H=json.load(open(t+'.json'))
    except Exception: print(t,'-'); continue
    a=np.array([h['a'] for h in H]); T=np.array([h['Ta'] for h in H]); K=np.array([h['K'] for h in H]); q=H[0]['q']; out=[]
    for i in range(len(a)-1):
        if T[i]*T[i+1]<0:
            j=slice(max(0,i-1),i+3); x=np.log(K[j]); m=x.mean(); c=np.polyfit(x-m,a[j],min(3,len(x)-1)); r=np.roots(np.polyder(c)); r=r[np.isreal(r)].real; r=r[(r>x.min()-m)&(r<x.max()-m)]
            if len(r): out.append('FOLD a=%.5f K=%.0f (%s) xi2~%.0e tail %.0e'%(np.polyval(c,r[0]),np.exp(r[0]+m),'max' if T[i]>0 else 'min',H[i+1]['xi2'],H[i+1]['tail']))
            else: out.append('T flip near a=%.5f'%a[i])
    print(t,'q=%.3f n=%d a:%.4f->%.4f max %.5f K last %.0f xi2 last %.0e lapse %.3f phi %.3f T %.1e'%(q,len(a),a[0],a[-1],a.max(),K[-1],H[-1]['xi2'],np.sqrt(abs(H[-1]['gttz'])),H[-1]['phi'],T[-1]),out)
