# wturn.py file : step through the upper-edge fold at q_W on two finer grids, watch the slope change sign
import light; from light import *
for ny,nt,al in ((106,42,6.2),(120,48,6.6)):
    light.ALM=al; b=Br.load(sys.argv[1],'wt','a'); b.name='wt'; b.tangent(); fitgrid(b,ny,nt,True); b.cur=None; b.tangent()
    if b.tan[1]<0: b.tan=(-b.tan[0],-b.tan[1])
    b.rec('WT start')
    for h in (1.4,.8,.8):
        ok=b.step(h); b.rec('WT h %g %s'%(h,ok)); sys.stdout.flush()
        if b.tan[1]<-1e-4: break
