from track import *; from qh import qcrit
# hairgo.py bare.pkl par(T|a) name amp0 hmax nmax [q=..]
f,par,name,amp,hmax,nmax=sys.argv[1],sys.argv[2],sys.argv[3],float(sys.argv[4]),float(sys.argv[5]),int(sys.argv[6]); o=dict(x.split('=') for x in sys.argv[7:])
g,U=load(f); g.q=float(o.get('q',8.)); q,m=qcrit(g,U,g.De); print('q_crit/qW',q/g.De,flush=True); t=Track(g,U,par,name); t.s=g.info(U)['rp']/g.p['rh']
P6=g.P[6][0].reshape(g.ny-1,g.nt); ph=m*P6; j=np.unravel_index(np.abs(ph).argmax(),ph.shape); m=m/ph[j]; V=U.copy(); V[:-1,:,6]=amp*m; W=np.zeros(g.shape); W[j[0],j[1],6]=P6[j]
print('peak at R %.3f c %.3f'%(g.R[j[0]],g.c[j[1]]))
r=t.solve(V,[(W,{},amp)],itmax=20,verb=1); assert r is not None; t.U=r; t.reref(); t.tangent()
if (t.tan[0]*W).sum()<0: t.tan=tuple(-x for x in t.tan)
t.rec('hair start'); print(run(t,.2,hmax,nmax,rr=int(o.get('rr',2))))
