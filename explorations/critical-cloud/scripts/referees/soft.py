# OUTSIDE CLAIMS (a)/(b): perturbation stiffer than background: c_ad=1, background c2(h)<=1 free. Also pure slow jumps.
import sys,time
from lib import *
rng=np.random.default_rng(5)
def dec(G,K):
    w=.02+G[:,:K]*1.5;c=np.clip(G[:,K:2*K]*1.3-.1,1e-4,1);a=G[:,2*K:3*K];J=3*np.clip((a-.4)/.6,0,1)**2;J[:,0]=0
    return J,w,c
def run(mode,K,gens=700,NP=100):
    def F(G):
        J,w,c=dec(G,K)
        if mode=='slow': c=np.ones_like(c) if False else c; o=batch(J,w,c,c,slow=1)
        elif mode=='slow_c1': o=batch(J,w,np.ones_like(c),slow=1)
        elif mode=='cad1': o=batch(J*0,w,c,np.ones_like(c))
        elif mode=='cad1slow': o=batch(J,w,c,np.ones_like(c),slow=1)
        return o[:,0]
    G=rng.random((NP,3*K));f=F(G)
    for g in range(gens):
        idx=np.argsort(rng.random((NP,NP)),1)[:,:3];b=np.argmax(f);s=rng.uniform(.3,.9,(NP,1))
        base=G[idx[:,0]] if rng.random()<.6 else G+s*(G[b]-G)
        H=base+s*(G[idx[:,1]]-G[idx[:,2]]);H=np.where(rng.random(H.shape)<rng.choice([.3,.9]),H,G);H=np.abs(H);H=np.where(H>1,2-H,H).clip(0,1)
        q=F(H);m=q>=f;G[m]=H[m];f[m]=q[m]
    b=np.argmax(f);return f[b],[x[b] for x in dec(G,K)]
np.set_printoptions(precision=4,suppress=True,linewidth=160)
for mode in('slow_c1','slow','cad1','cad1slow'):
    for K in (3,6,12):
        for rep in range(2):
            v,(J,w,c)=run(mode,K)
            ca=c if mode.startswith('slow') else np.ones(K)
            if mode=='slow_c1':c=ca=np.ones(K)
            if mode=='cad1':J=J*0
            o=batch(J,w,c,ca,slow=int('slow' in mode),delta=.004)[0]
            print(mode,K,'best %.5f fine %.6f'%(v,o[0]),'uany %.5f h %.3f'%(o[1],o[9]),flush=True)
            if rep==1: print('  J',J,'\n  w',w,'\n  c2',c)
