"""W(x,x) and the lowest-order chance for many rules on the same kind of points."""
import sys,time
from lib import *
what=sys.argv[1].split(',');sizes=[tuple(map(int,s.split('x'))) for s in sys.argv[2].split(',')]
rg=np.random.default_rng(5);
g=np.eye(4)+0.35*rg.normal(size=(4,4));GEN=g/abs(np.linalg.det(g))**.25
for w in what:
  for N,Rp in sizes:
    acc=[]
    for r in range(Rp):
        rng=np.random.default_rng(777000+N*13+r)
        if w=='Z4':p,T=lattice(N,rng)
        elif w=='generic':p,T=lattice(N,rng,GEN)
        elif w=='bcc':  # body-centred, density one
            B=np.array([[1,0,0,.5],[0,1,0,.5],[0,0,1,.5],[0,0,0,.5]])*2**.25;p,T=lattice(N,rng,B)
        elif w.startswith('jit'):p,T=lattice(N,rng,jit=float(w[3:]))
        else:p,T=sprinkle(N,rng)
        C,n,s2=order(p)
        if w=='mean':R=R_mean(C,s2)
        elif w.startswith('mean'):R=R_mean(C,s2,float(w[4:]))
        elif w.startswith('mass'):R=R_link(C,n,float(w[4:])**2)
        elif w=='layer':R=R_layer(C,n)
        elif w.startswith('layer'):R=R_layer(C,n,float(w[5:]))
        else:R=R_link(C,n)
        del C,n,s2
        D=R-R.T;del R
        h,mid=window(p,T);b=.5*np.sqrt((D**2).sum(1))
        Ab,l,V=absD(D);del V;d=Ab.diagonal()/2;hh=h@h
        row=[len(p),d[mid].mean(),b[mid].mean(),d.mean()]
        for k in(2,3,4):row+=[quad(h,Ab,D,k)/hh,(h*h*d**k).sum()/hh]
        acc.append(row)
    a=np.mean(acc,0);s=np.std(acc,0)/max(1,Rp-1)**.5
    print(f"{w:9s} N={a[0]:.0f} T={T:.2f} w_mid={a[1]:.4f}+-{s[1]:.4f} bound={a[2]:.4f} w_all={a[3]:.4f} | total/contact n2 {a[4]:.2e}/{a[5]:.2e}={a[4]/a[5]:.2f} n3 {a[6]:.2e}/{a[7]:.2e}={a[6]/a[7]:.2f} n4 {a[8]:.2e}/{a[9]:.2e}={a[8]/a[9]:.2f}",flush=True)
