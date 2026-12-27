from sv import *
import sys
for f in sys.argv[1:]:
    P,u,a,q2=load(f); z=np.load(f); T=z['T0'].reshape(u.shape)*np.array([1]*6+[float(z['c7'])]); print(f,a,'Ta',float(z['T1']))
    for F in range(7):
        t=np.abs(T[...,F]); i,j=np.unravel_index(t.argmax(),t.shape); print('  f%d max %.2e at s=%.3f w=%.4f (k=%d) rms %.2e umax %.3g'%(F,T[i,j,F],P.s[i],P.w[j],P.nw-j,np.sqrt((T[...,F]**2).sum()/P.nrm()),np.abs(u[...,F]).max()))
