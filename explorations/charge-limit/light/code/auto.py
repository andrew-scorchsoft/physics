# auto.py src target_spec name [phi] : homotopy at q_W to an edge-field shape, raise (or lower) its amplitude until the scalar peak at q_W is phi, lower q through the fold, then climb in amplitude to the top
import light; from light import *; from homo2 import homo,full; from search import *; from topa import topa
if __name__=='__main__':
    src,tg,name=sys.argv[1],json.loads(sys.argv[2]),sys.argv[3]; phi=float(sys.argv[4]) if len(sys.argv)>4 else .985
    b=Br.load(src,name,'a'); b.name=name; b.d=None
    if getattr(b,'oldmap',False): assert b.regrid(NY,NT,alfor(b),kpar(b))
    if tg: assert homo(b,tg,NY,NT,save='h')
    b.g.mode='a'; sp=full(b); b.a=1.; b.g.a0=1.; setspec(b,sp); b.tan=None; b.cur=None; b.tangent(); d=b.rec('homotopy done'); b.save('h1')
    sg=1 if d['Phimax']<phi else -1; b.tan=(b.tan[0]*sg*np.sign(b.tan[1]),abs(b.tan[1])*sg)
    if abs(d['Phimax']-phi)>.03: print(run(b,h=2.,hmax=8.,nmax=40,tmax=1500,stop=lambda b:(b.d['Phimax']-phi)*sg>0,ny=NY,nt=NT))
    a=b.a; setspec(b,[[t[0]*a]+t[1:] for t in light.NN]); b.a=1.; b.g.a0=1.; b.g.mode='q'; b.cur=None; b.tan=None; b.tangent(); b.tan=(-b.tan[0]*np.sign(b.tan[1]),-abs(b.tan[1])); b.save('w'); print('amplitude factor',a,json.dumps(light.NN),flush=True)
    print(run(b,h=2.,hmax=3.5,nmax=40,tmax=1500,stop=lambda b:b.tan[1]>-.04 or b.d['rq']<.85,ny=NY,nt=NT)); b.save('q')
    light.PIN[0]=True; up(b); grid(b); L=topa(b); out(b,'top'); print('TOP q %.6f shape factor %.5f grid %dx%d'%(L[-1][1],L[-1][0],NY,NT),flush=True)
