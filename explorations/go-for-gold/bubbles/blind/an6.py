import pickle,glob,numpy as np
from core import *
A=[];B=[];c=0
for f in glob.glob('adv*.pkl'): a,b,k=pickle.load(open(f,'rb'));A+=a;B+=b;c+=k
print('A walks',len(A),'best mu:',['%.2e (lam %.1e,%s)'%(z[5],z[4],z[0]) for z in sorted(A,key=lambda z:-z[5])[:8]],'crossings refused',c)
def ch(z):
    h,G=z[1],z[2]; n=np.linalg.norm; X=z[3];d=n(X[:,None]-X[None],axis=-1); d=d[d>0]
    return 'I4h/|h|^4 %.0e minI4G %.0e r %.1e..%.1e |h|r/|G| %.0e..%.0e'%(I4(h)/n(h)**4,min([I4(g)/n(g)**4 for g,t in zip(G,z[0]) if t=='B'] or [0]),d.min(),d.max(),n(h)*d.min()/max(n(g) for g in G),n(h)*d.max()/min(n(g) for g in G))
print('B walks',len(B),'M+',sum(z[4]>0 for z in B),'M- reached',sum(z[4]<=0 for z in B)); 
print(' M+ min mu',min(z[5] for z in B if z[4]>0),' M- mus',['%.1e'%z[5] for z in B if z[4]<=0][:8])
for z in sorted(B,key=lambda z:z[4])[:8]: print('  lam %.2e mu %.3f %s'%(z[4],z[5],z[0]),ch(z))
