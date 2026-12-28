"""Is the Lanczos run long enough? Same web, 80 steps against 200, for one middle point and blobs of width 1, 1.5, 2.5."""
from web4 import *
rng=np.random.default_rng(1001); p,T=sprinkle(4,int(sys.argv[2]),rng); D=link_rule(p,sys.argv[1]); s0=1.5; F,c=blobs(p,T,s0,1.4,rng); G=(F,c*(4*pi*s0*s0)**2)
B=np.stack([np.eye(1,len(p),int(np.argmin((p**2).sum(1))))[0]]+[np.exp(-(p**2).sum(1)/(2*s*s))/(2*pi*s*s)**2*(4*pi*s) for s in (1.,1.5,2.5)],1)
for g,n in ((None,"SJ"),(G,"smooth first")): print(len(p),n,"80:",quad_abs(D,B,g,80),"200:",quad_abs(D,B,g,200),flush=True)
