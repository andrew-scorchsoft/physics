from lib import *
o=shoot(.5,1.0,2.,1.);print(o)
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
xs=[1.0,1.05,1.2,1.35,1.6,2.5];bs=[.01,1,100,1e4]
fig,ax=plt.subplots(len(bs),len(xs),figsize=(24,16))
lr=np.linspace(-7,4,160);w=np.linspace(0.02,1.6,160)
for i,b in enumerate(bs):
  for j,x in enumerate(xs):
    A=w
    RR,AA=np.meshgrid(np.exp(lr),A);o=grid(RR,AA,x,b,1e-8,10.)
    G=o[:,0].copy();G[o[:,2]!=1]=np.nan;G=G.reshape(RR.shape)
    a=ax[i,j];a.pcolormesh(lr,A,np.clip(G,-3,3),cmap='coolwarm');a.contour(lr,A,G,[0],colors='k')
    a.contourf(lr,A,np.isnan(G)*1.,[.5,2],colors=['grey']);a.axhline(1/x,color='g');a.axhline(2**-.5,color='y',ls=':')
    a.set_title(f'x={x} b={b}');
plt.tight_layout();plt.savefig('map.png',dpi=50)
