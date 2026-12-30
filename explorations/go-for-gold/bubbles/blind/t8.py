# sharpened bound: sqrt(I4-w^2) >= sqrt I4(h) + sum sqrt I4(Ga)/ra^2 on M>=0 samples; also violated on every M<0 sample?
import pickle,glob
from gen2 import *
o=sum([pickle.load(open(f,'rb')) for f in glob.glob('out*.pkl')],[]); mn=9e9;c=0
for z in o:
    if z[5]<=0: continue
    typ,_,h,G,X=z[:5]; x=pts(X); r=np.linalg.norm(x[:,None]-X[None],axis=-1); x=x[r.min(1)>1e-3*r.min(0).max()*0+1e-9]; r=np.linalg.norm(x[:,None]-X[None],axis=-1)
    q=quant(x,h,G,X)[1]; b=np.sqrt(I4(h))+sum(np.sqrt(I4(g))/r[:,a]**2 for a,g in enumerate(G) if typ[a]=='B'); mn=min(mn,(np.sqrt(np.maximum(q,0))/b).min()); c+=1
print(c,'samples; min sqrt(I4-w2)/bound =',mn)
