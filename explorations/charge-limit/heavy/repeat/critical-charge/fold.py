import json,sys,numpy as np
from scipy.interpolate import CubicHermiteSpline
for t in sys.argv[1:]:
    H=json.load(open(t+'.json')); q2=np.array([(h['q']*2)**2 for h in H]); T=np.array([h['Ta'] for h in H]); lK=np.log([h['K'] for h in H]); a=H[0]['a']
    for i in range(len(H)-1):
        if T[i]*T[i+1]<0:
            # arclength between the points from the log: chord estimated by trapezoid consistency
            ds=(q2[i+1]-q2[i])/((T[i]+T[i+1])/2) if abs(T[i]+T[i+1])>.03 else None; L=[l for l in open(t+'.log') if '#%d ds='%(i+1) in l]; ds=float(L[0].split('ds=')[1].split()[0]); c=CubicHermiteSpline([0,ds],[q2[i],q2[i+1]],[T[i],T[i+1]]); x=np.linspace(0,ds,4001); y=c(x); j=y.argmin() if T[i]<0 else y.argmax(); print(t,'a',a,'%s in q at q/qW %.5f'%('min' if T[i]<0 else 'max',np.sqrt(y[j])/2),'K there ~ %.4g'%np.exp(np.interp(x[j],[0,ds],lK[i:i+2])),'phi %.3f'%np.interp(x[j],[0,ds],[H[i]['phi'],H[i+1]['phi']]))
    print('  ',' '.join('%.5f:%.4g'%(h['q'],h['K']) for h in H))
