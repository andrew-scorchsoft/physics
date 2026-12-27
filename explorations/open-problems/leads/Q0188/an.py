import numpy as np,glob
n=0;D=[]
for f in glob.glob('r[0-9]*.npz'):
    z=np.load(f); n+=z['n']; D.append(z['d'])
d=np.concatenate(D); p=d[:,0]*d[:,1]; m=p.sum()/n; e=np.sqrt((p**2).sum()/n-m*m)/n**.5
print('N',n,'in dom',len(d),'I=%.4e +- %.1e'%(m,e),'nan',np.isnan(p).sum(),'min f %.3e'%d[:,1].min(),'max Im/Re',abs(d[:,2]/d[:,1]).max())
for lo,hi in((0,1.2),(1.2,2),(2,4),(4,8),(8,1e9)):
    k=(d[:,4]>=lo)&(d[:,4]<hi); print(lo,hi,'%.3e'%(p[k].sum()/n))
for i in range(4):
    z=np.load('r%d.npz'%(i+1)); print('%.4e'%((z['d'][:,0]*z['d'][:,1]).sum()/z['n']))
