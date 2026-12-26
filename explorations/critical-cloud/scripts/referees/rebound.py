# TRUE rebound: m/r peaks, falls by >dip, then rises again by >dip, still stable. Maximise the final m/r.
from lib2 import *
import sys
np.set_printoptions(precision=5,suppress=True,linewidth=170)
iso=batch([0.],[9.],[1.],delta=.005)[0,6];rng=np.random.default_rng(int(sys.argv[1]));SL=int(sys.argv[2])
# (ii) DE with forced dips
def dec(G,K):
    a,b,c=G[:,:K],G[:,K:2*K],G[:,2*K:]
    J=np.where(a>.3,14*((a-.3)/.7)**2,0.);J[:,0]=0;return J,10**(-3+4*b),np.minimum(1,10**(-3+3.6*c))
for dip in (.01,.05,.2,.5,1.):
  for K in(3,5,8):
    bestv=-1
    for rep in range(4):
        NP=80;G=rng.random((NP,3*K));f=batch(*dec(G,K),dip=dip,slow=SL)[:,4]
        for g in range(250):
            idx=np.argsort(rng.random((NP,NP)),1)[:,:3];b=np.argmax(f);s=rng.uniform(.3,.9,(NP,1))
            base=G[idx[:,0]] if rng.random()<.6 else G+s*(G[b]-G)
            H=base+s*(G[idx[:,1]]-G[idx[:,2]]);H=np.where(rng.random(H.shape)<rng.choice([.3,.9]),H,G);H=np.abs(H);H=np.where(H>1,2-H,H).clip(0,1)
            q=batch(*dec(H,K),dip=dip,slow=SL)[:,4];m=q>=f;G[m]=H[m];f[m]=q[m]
        b=np.argmax(f)
        if f[b]>bestv: bestv=f[b];X=[x[b] for x in dec(G,K)]
    o=batch(*X,delta=.005,dip=dip,slow=SL)[0];print('dip',dip,'K',K,'rebound stable best',round(o[4],6),'minus iso %.2e'%(o[4]-iso),'first peak',round(o[10],4),*X,flush=True)
