# qtop.py src name : lower q at fixed edge field from src to the fold, then the top in amplitude
import light; from light import *; from homo2 import full; from search import *; from topa import topa
src,name=sys.argv[1:3]; b=Br.load(src,name,'a'); b.name=name; b.d=None
sp=full(b); b.a=1.; b.g.a0=1.; setspec(b,sp); b.g.mode='q'; b.cur=None; b.tan=None; b.tangent(); b.tan=(-b.tan[0]*np.sign(b.tan[1]),-abs(b.tan[1])); b.rec('start')
print(run(b,h=1.,hmax=3.5,nmax=40,tmax=1500,stop=lambda b:b.tan[1]>-.04 or b.d['rq']<.85,ny=NY,nt=NT)); b.save('q')
light.PIN[0]=True; up(b); grid(b); L=topa(b); out(b,'top'); print('TOP q %.6f shape factor %.5f grid %dx%d'%(L[-1][1],L[-1][0],b.g.ny,b.g.nt),flush=True)
