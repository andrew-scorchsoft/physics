from sv import *
import sys
for f in sys.argv[1:]:
    P,u,a,q2=load(f); z=np.load(f); P.ref=z['ref'] if len(z['ref']) else None; P.c7=float(z['c7']); d=P.diag(u,q2); print(f,P.nw,P.ns,'kap',P.kap,'L',P.L,'sc',P.sc)
    x=d['xi2'].copy(); x[:2]=0;x[-2:]=0
    for _ in range(4): i,j=np.unravel_index(x.argmax(),x.shape); print('  xi2 %.1e s %.3f w %.4f'%(x[i,j],P.s[i],d['W'][j])); x[max(0,i-4):i+5]=0
    V=np.polynomial.chebyshev.chebvander(2*P.x-1,P.nw-1)
    for F in range(7):
        c=np.abs(np.linalg.solve(V,u[:,:,F].T))*(P.c7 if F==6 else 1); t=c[-3:].max(0); i=t.argmax(); print('  f%d tail %.1e at s=%.3f ; s=lowest %.1e'%(F,t[i],P.s[i],t[:8].max()), 'spec',' '.join('%.0e'%v for v in c[::3,i]))
