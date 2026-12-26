from flow import *
import time
def pr(nm,M,phs,Qs=(0.,)):
    for Q in Qs:
        for ph in phs:
            o=row(M,ph,Q)
            if o is None: print(nm,ph,Q,'none');continue
            print('%-14s n%d s%.3f ph%5.2f Q%4.1f H%7.4f cs2 %8.5f (T %8.5f) vB2 %.5f U %.5f NEW %8.5f ratio %.4f a>=0 %s neg%d nze%d'%(nm,M['n'],M['s'],ph,Q,o['H'],o['cs2'],o['cs2T'],o['vB2'],o['U'],o['NEW'],o['ratio'],o['S']*M['n']>=M['n']-1-1e-7,o['neg'],o['nze']))
t=time.time()
pr('cosh1/r3',dict(n=2,s=1.,U=coshU(2,1/3**.5,1.),K=one),[.3,1,2,3,4.5])
g=.606;b=2.057;m2=(12*g*g-2*b);s=2-np.sqrt(4-m2) if False else 2-np.sqrt(4-(12*g*g-2*b))
print('s DGR',s)
pr('GN/DGR',dict(n=3,s=s,U=coshU(3,g,s),K=one),[.5,1,2,3,4,6])
print(time.time()-t)
