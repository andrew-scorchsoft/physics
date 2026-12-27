import numpy as np
D=np.load('./run.npz',allow_pickle=False)
T=float(D['T']); S=[(D[f't_{s}'],D[f'r_{s}'],D[f'pn_{s}'],D[f'pv_{s}']) for s in range(3)]
def tube(t,r,a=.4,b=.3): return r<a*np.minimum(t,T-t)+b
W0=np.arange(2.5,T-.5-1.2,1.25); C=W0+.625
def slope(x,y): return np.polyfit(x,np.log(y),1)[0]
