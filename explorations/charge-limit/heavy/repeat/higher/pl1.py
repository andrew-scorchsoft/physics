from planar import *
for rat in (1.2,1.16,1.12,1.13,1.14,1.3):
    p=run(rat)
p=run(1.2,verb=False); 
for c in np.linspace(0,2*np.pi,25): S=shoot(p,c,1); y=S.y[:,-1]; print('%.3f end r %.2f phi %.3g a %.3f b %.3f E %.3g p %.3g'%(c,S.t[-1],y[4],y[0],y[1],y[2],y[3]))
