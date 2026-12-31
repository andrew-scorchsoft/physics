"""Own HMC (sampler's matrices only as data) with reference density sqrt(sum|Pf_v|^2) e^-V for variants (l,q) = susy(1,1), (1,-1), (-1,i).
Scale-invariant ratios: Z_v/Z_0 and 40/3 <Q>_v, 112<Q^2>_v  with Q=|T|^2/(32 V)  (=1 iff Beta(3/2,37/2) first two moments)."""
import numpy as np, sys, time
import sys; sys.path.insert(0,'..'); from paths import SAMPLER as SRC
ns={}; exec(open(SRC).read().split('def get(x')[0],ns); lin,qf,quad,pf=[ns[k] for k in('lin','qf','quad','pf')]
seed=int(sys.argv[1]); n=int(sys.argv[2]); steps=int(sys.argv[3]); burn=steps//5; rng=np.random.default_rng(seed)
lam=np.zeros(72); lam[24:56]=1; fu=np.zeros(72); fu[56:]=1
VAR=[(1,1),(1,-1),(-1,1j)]
MASK=[1+(l-1)*np.outer(lam,lam)+(q-1)*np.outer(fu,fu) for l,q in VAR]
v=np.array([0.52]*12+([0.063]*3+[0.34])*6+[0.85]*8)/2
def ug(x):
    m=(lin@x.T).T.reshape(len(x),72,72); xx=(x[:,:,None]*x[:,None,:]).reshape(len(x),-1); vals=qf@xx.T
    V=(vals**2).sum(0); g=4*((qf.T@vals).T.reshape(len(x),44,44)@x[:,:,None])[:,:,0]; lds=[];gs=[]
    for K in MASK:
        M=m*K; iv=np.linalg.inv(M); lds.append(.5*np.linalg.slogdet(M)[1]); gs.append(-.5*(lin.T@(iv*K).reshape(len(x),-1).T).T.real)
        # d log|Pf| = 1/2 Re tr(M^-1 dM) = -1/2 Re sum iv_ij dM_ij (antisym)
    lds=np.array(lds); m0=lds.max(0); w=np.exp(2*(lds-m0)); s=w.sum(0)
    return V-m0-.5*np.log(s), g-sum((wi/s)[:,None]*gi for wi,gi in zip(w,gs))
x=rng.normal(size=(n,44))*np.sqrt(v)*1.3; u,g=ug(x)
if seed==0:
    i=7; e=np.zeros(44); e[i]=1e-5; print('grad check',(ug(x+e)[0]-ug(x-e)[0])[:3]/2e-5,g[:3,i])
T0=[];acc=0;t0=time.time(); h0=0.16
def meas(x):
    out=[]
    for z in x:
        m=(lin@z).reshape(72,72); q=quad(z); S=(q**2).sum(); tr=(q[:24].reshape(3,8)[:,6]**2).sum()  # trace comp (W-B)/4
        P=np.array([pf(m*K) for K in MASK]); ref=np.sqrt((abs(P)**2).sum()); out.append(np.r_[P/ref,tr/S])
    return out
for s in range(steps):
    h=h0*np.sqrt(v)*rng.uniform(.7,1.2,(n,1))*3; y=x;p=rng.normal(size=x.shape);H=.5*(p*p).sum(1)+u;gy=g
    for _ in range(4):
        p=p-.5*h*gy; y=y+h*p; uy,gy=ug(y); p=p-.5*h*gy
    ok=np.log(rng.random(n))<H-.5*(p*p).sum(1)-uy
    x=np.where(ok[:,None],y,x);u=np.where(ok,uy,u);g=np.where(ok[:,None],gy,g);acc+=ok.mean()
    if s<burn and s%10==9: h0*=1.1 if ok.mean()>.7 else .9
    if s>=burn and s%3==0: T0.append(meas(x))
A=np.array(T0); np.save(f'mc_{seed}.npy',A); print('seed',seed,'acc',acc/steps,'h',h0,'time',time.time()-t0)
