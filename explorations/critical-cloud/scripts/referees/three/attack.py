import numpy as np, sys, time
rng=np.random.default_rng(7)
def crit(k,D,ca,h,v0=1e-3,every=1):
    """k: softness per cell (B,n); D: jump at start of cell; ca: c_ad^2 per cell. returns max v over all stable truncations, and vmax."""
    B,n=k.shape; v=np.full(B,v0); u=3-0.6*v0*np.ones(B); lm=np.zeros(B)
    m=np.ones(B); piv=3*m*u*ca[:,0]; best=v.copy(); alive=np.ones(B,bool); vm=v.copy()
    F=lambda v,u,k:(v*(u-1),u*(3-u)-u*v*k)
    g=0.5/np.sqrt(3); 
    # 2-pt Gauss shape
    N=np.array([[.5+g,.5-g],[.5-g,.5+g]]); dN=np.array([-1/h,1/h])
    for j in range(n):
        u=u*np.exp(-v*D[:,j]); kk=k[:,j]
        a1,b1=F(v,u,kk); a2,b2=F(v+h/2*a1,u+h/2*b1,kk); a3,b3=F(v+h/2*a2,u+h/2*b2,kk); a4,b4=F(v+h*a3,u+h*b3,kk)
        vn=v+h/6*(a1+2*a2+2*a3+a4); un=u+h/6*(b1+2*b2+2*b3+b4); a4,b4=F(vn,un,kk)
        K00=K01=K11=0
        for q,t in enumerate((.5-g,.5+g)):
            H0=(1+2*t)*(1-t)**2;H1=t*(1-t)**2;H2=t*t*(3-2*t);H3=t*t*(t-1)
            vq=H0*v+H1*h*a1+H2*vn+H3*h*a4; uq=H0*u+H1*h*b1+H2*un+H3*h*b4
            mq=m*np.exp(h*(t*u+ (t*t/2)*(un-u)))
            wq=mq*uq*h/2; s0=dN[0]+3*N[q,0]; s1=dN[1]+3*N[q,1]
            K00=K00+wq*(ca[:,j]*s0*s0-4*vq*N[q,0]**2); K01=K01+wq*(ca[:,j]*s0*s1-4*vq*N[q,0]*N[q,1]); K11=K11+wq*(ca[:,j]*s1*s1-4*vq*N[q,1]**2)
        p=piv+K00; m2=m*np.exp(h*(u+un)/2)
        alive&=p>0
        piv=K11-K01**2/np.where(p>0,p,1); alive&=piv>0
        # rescale to avoid overflow
        piv=piv/m2; m=np.ones(B); v,u=vn,un
        best=np.where(alive,np.maximum(best,v),best); vm=np.maximum(vm,v)
        if not alive.any(): break
    return best,vm
def grid(h,L=7.5): return int(round(L/h))
for h in(.02,.01,.005,.0025):
    n=grid(h); o=np.ones((1,n)); b,vm=crit(o,0*o,o,h); print('isothermal h',h,b[0],vm[0])
h=.01; n=grid(h)
print('max over 0.0-width of step dv: v step near v* ~',2.4345*.2173*h)
def prof(B,mode):
    k=np.ones((B,n)); D=np.zeros((B,n)); ca=np.ones((B,n)); x=np.arange(n)
    for b in range(B):
        for _ in range(rng.integers(0,4)):
            a,c=sorted(rng.integers(0,n,2)); k[b,a:c+1]+=10**rng.uniform(-4,1.5 if mode else -1)
        for _ in range(rng.integers(0,5)): D[b,rng.integers(1,n)]+=10**rng.uniform(-4,1 if mode else -1)
        if rng.random()<.3: k[b]+=10**rng.uniform(-4,1)*np.exp(-x*h*rng.uniform(.2,3))
        r=rng.random()
        if r<.35:
            a,c=sorted(rng.integers(0,n,2)); ca[b,a:c+1]=rng.uniform(0.01,1)
        elif r<.5: ca[b]=np.minimum(1,1/k[b]*rng.uniform(1,3))
    return k,D,ca
t=time.time(); tot=0; over=0; reach=0; top=[]
while time.time()-t<240:
    k,D,ca=prof(2000,rng.random()<.5); b,vm=crit(k,D,ca,h); tot+=2000; reach+=(vm>2.4345).sum()
    over+=(b>2.434503).sum(); top.append(b.max())
print('random clouds',tot,'whose v passes v* somewhere',reach,'stable above v*',over,'largest stable v',max(top))
# hill climb from strongly non-isothermal starts, coarse parameters: 12 log-softness bins, 12 jumps, 12 c_ad
def ex(p):
    B=len(p); idx=np.minimum((np.arange(n)*12)//n,11)
    k=1+p[:,:12][:,idx]**2; ca=1/(1+p[:,24:36][:,idx]**2); D=np.zeros((B,n)); pos=(np.arange(12)*n)//12+20; D[:,pos]=p[:,12:24]**2; return k,D,ca
for s in range(8):
    p=rng.normal(size=36)*.7; sg=.4; f=crit(*ex(p[None]),h)[0][0]; f0=f
    for it in range(120):
        q=p+sg*rng.normal(size=(150,36))*(rng.random((150,36))<.4); fb=crit(*ex(q),h)[0]; i=fb.argmax()
        if fb[i]>f: f=fb[i];p=q[i]
        else: sg*=.8
    print('climb',s,'%.4f -> %.6f'%(f0,f),'remaining softness %.1e jumps %.1e cad %.1e'%((p[:12]**2).max(),(p[12:24]**2).max(),(p[24:36]**2).max()))
