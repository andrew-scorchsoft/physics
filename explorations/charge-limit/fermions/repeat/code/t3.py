from lib import *
from scipy.optimize import brentq
print(shoot(.5,1.,2.,1.)[:6]);print(dust(.8,1.3,.4)[:8]); print(dust(.8,1.3,.01)[:8],shoot(.8,1/1.3,1.3,0.)[:6])
# for each y1 scan R0 sign changes
for x in [1.02,1.05,1.0756,1.1,1.2,1.3,1.4,1.5]:
    print('x',x)
    for y1 in [.02,.1,.2,.3,.5,.7,.9,1.2,1.5,2,3,5]:
        lr=np.linspace(-4,4,161);os=np.array([dust(np.exp(q),x,y1,1e-8) for q in lr]);G=np.where((os[:,2]==1),os[:,0],np.nan)
        res=[]
        for i in range(160):
            if G[i]*G[i+1]<0:
                q=brentq(lambda q:dust(np.exp(q),x,y1)[0],lr[i],lr[i+1],xtol=1e-12);o=dust(np.exp(q),x,y1);res.append((round(np.exp(q),4),round(o[1],5),round(o[7],3)))
        ok=np.where(np.isfinite(G))[0]
        print('  y1',y1,res,'R0 valid from',np.exp(lr[ok[0]]) if len(ok) else None,flush=True)
