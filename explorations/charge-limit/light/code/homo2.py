# homo2.py src target_spec name : straight-line homotopy between edge fields at fixed q. target_spec is a full list of [c,b,n(,k)] terms with a=1
import light; from light import *; from remap import orth,shear; from search import setspec,mub,linm,up
def full(b):
    n=light.NN; n=n if isinstance(n,list) else [[1.,1.,n]]; return [[t[0]*b.a]+list(t[1:]) for t in n]
def homo(b,tgt,NY,NT,dt=.25,save=None):
    s0=full(b); b.a=1.; b.g.a0=1.; b.g.mode='a'; keys=[tuple(t[1:]) for t in s0]+[tuple(t[1:]) for t in tgt if tuple(t[1:]) not in [tuple(u[1:]) for u in s0]]
    c0=np.array([sum(t[0] for t in s0 if tuple(t[1:])==k) for k in keys]); c1=np.array([sum(t[0] for t in tgt if tuple(t[1:])==k) for k in keys]); sp=lambda t:[[float(x)]+list(k) for x,k in zip(c0+(c1-c0)*t,keys)]
    t=0.; setspec(b,sp(0.)); b.tan=None
    while t<1-1e-12:
        dt=min(dt,1-t); X=linm(b,[mub(b.g,[1.]+list(k)) for k in keys]); dU=sum(x*y for x,y in zip((c1-c0)*dt,X[2:])); V=pred(b.U,dU,None,1.); setspec(b,sp(t+dt)); V[:,0]=b.g.dbc(1.)[:,0]
        r=b.g.solve(V,1.,itmax=9)
        if r is None or r[0][...,LG].min()<=0:
            setspec(b,sp(t)); dt/=2.5; print('halve',t,dt,flush=True)
            if dt<1e-3: return False
            continue
        b.U=r[0]; t+=dt; b.a=1.
        ok=orth(b,ny=NY,nt=NT,fac=FAC) if shear(b)>SHM else fitgrid(b,NY,NT)
        if ok is None or not ok: b.g.setref(lowpass(b.g,b.U,.7)); b.U=b.g.solve(b.U,1.,itmax=9)[0]
        b.rec('t %.3f'%t); 
        if save: b.save(save)
        dt*=1.6 if b.g.its<=5 else 1.
    s=[u for u in sp(1.) if abs(u[0])>1e-13]
    if len(s)==1 and s[0][1]==1.: b.a=s[0][0]; b.g.a0=b.a; n=s[0][2] if len(s[0])==3 else [[1.]+s[0][1:]]; setspec(b,n)   # one term: a carries the amplitude
    else: setspec(b,s)
    return True
if __name__=='__main__':
    f,tg,name=sys.argv[1],json.loads(sys.argv[2]),sys.argv[3]; NY=int(os.environ.get('NY',104)); NT=int(os.environ.get('NT',38)); b=Br.load(f,name,'a'); b.name=name
    if getattr(b,'oldmap',False): assert b.regrid(NY,NT,alfor(b),kpar(b))
    if homo(b,tg,NY,NT,save='h'): b.g.mode='a'; b.tangent(); b.rec('done'); b.save('k000')
