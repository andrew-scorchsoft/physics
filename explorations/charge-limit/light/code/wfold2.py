# wfold.py file : fold in amplitude at fixed q on several grids
import light; from light import *; from search import refold,up; from remap import orth,shear
for ny,nt,al in ((104,40,7.4),(114,44,7.6),(126,48,7.8)):
    light.ALM=al; b=Br.load(sys.argv[1],'wf','a'); b.name='wf'; b.tangent(); up(b)
    ok=orth(b,ny=ny,nt=nt,fac=FAC) if shear(b)>.3 else fitgrid(b,ny,nt,True); b.cur=None; b.tangent(); up(b); r=refold(b,1e-4,7); d=b.rec('fold %s'%r); print('WFOLD rq %.6f a %.6f grid %dx%d K %.4g xi2b %.1e nodes %.1e'%(d['rq'],b.a,b.g.ny,b.g.nt,d['Kmax'],d['xi2b'],d['nodes']),flush=True)
