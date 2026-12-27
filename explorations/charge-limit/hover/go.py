from track import *
# go.py start.pkl par dir h hmax nmax name [nt ny dl] [lim]
f,par,dr,h,hmax,nmax,name=sys.argv[1],sys.argv[2],float(sys.argv[3]),*map(float,sys.argv[4:6]),int(sys.argv[6]),sys.argv[7]
o=dict(x.split('=') for x in sys.argv[8:]); g,U=load(f); 
if 'q' in o: g.q=float(o['q'])
t=Track(g,U,par,name); t.s=float(o['s']) if 's' in o else g.info(U)['rp']/g.p['rh']
kw={k:(int if k in('nt','ny') else eval)(o[k]) for k in ('nt','ny','dl','rh','sg','ep') if k in o}
U0=U
if kw: assert t.rechart(**kw),'rechart'
if 's' not in o: t.s=t.g.info(t.U)['rp']/t.g.p['rh']
t.reref(); t.tangent(); 
if t.tan[1]*dr<0: t.tan=tuple(-x for x in t.tan)
t.rec('start'); lo,hi=map(float,o.get('lim','-1e9,1e9').split(','))
print(run(t,h,hmax,nmax,stop=lambda d:not(lo<t.g.p[par]<hi),rr=int(o.get('rr',2)),tmax=float(o.get('tmax',1e9))))
