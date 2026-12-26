import numpy as np
# vectorised over population: N equal steps layers; states x,y,L arrays. J per layer applied at layer end, k per layer
def runv(k,J,mode,U,n=40):
    P,N=k.shape
    e2=np.exp(2*U[:,0]); y=e2*np.exp(-(e2/6-e2**2/120))*np.ones(P); x=e2/3-e2**2/30+e2**3/315
    # exact isothermal start for L
    Z=(2-x)/(2*y-x*x); L=1/(1/y-Z)
    best=x.copy(); al=np.ones(P,bool); fin=x.copy(); cont=y*0
    def f(x,y,L,kk):
        K=x*(1+kk); return y-x,y*(2-K),-K*L*L/y+6*L-4*y-y*L/x
    def step(x,y,L,kk,h):
        a=f(x,y,L,kk); b=f(x+h/2*a[0],y+h/2*a[1],L+h/2*a[2],kk); c=f(x+h/2*b[0],y+h/2*b[1],L+h/2*b[2],kk); d=f(x+h*c[0],y+h*c[1],L+h*c[2],kk)
        return [s+h/6*(p+2*q+2*r+t) for s,p,q,r,t in zip((x,y,L),a,b,c,d)]
    with np.errstate(all='ignore'):
      for i in range(N):
        h=(U[:,i+1]-U[:,i])/n
        for _ in range(n):
            X,Y,M=step(x,y,L,k[:,i],h)
            dead=al&~(M>0)
            if dead.any():
                hh=np.where(np.isfinite(M),h*L/(L-M),h/2)
                for _ in range(8):
                    a,b,c=step(x,y,L,k[:,i],hh); hh=np.clip(hh-c/f(a,b,c,k[:,i])[2],0,h)
                a,b,c=step(x,y,L,k[:,i],hh)
                best=np.where(dead&np.isfinite(a),np.maximum(best,a),best); al&=~dead
            x=np.where(al,X,x);y=np.where(al,Y,y);L=np.where(al,M,L)
            best=np.where(al,np.maximum(best,x),best)
        yn=y*np.exp(-J[:,i])
        if mode=='fast': L=1/(1/yn-1/y+1/L)
        y=yn
    return best
if __name__=='__main__':
    import sys
    X0=2.43450306787798
    # one-jump scans
    for mode in('fast','slow'):
        for J in(1e-4,.1,.5,1.5,4):
            us=np.linspace(-2.9,2.2,103); U=np.stack([np.full(103,-3.),us,us+6],1); 
            k=np.zeros((103,2));JJ=np.zeros((103,2));JJ[:,0]=J
            b=runv(k,JJ,mode,U,600); i=b.argmax(); print(mode,J,'max gain/J',(b[i]-X0)/J,'at u',us[i],'x',b[i]); 
            if J==1e-4: print(np.round((b-X0)/J,5)[::6])
    # DE global
    rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)
    for mode in('fast','slow'):
      for N in (4,8,14):
        P=400;D=3*N
        def dec(p):
            k=np.maximum(p[:,:N],0)*3;J=np.maximum(p[:,N:2*N],0)*3
            d=np.exp(3*p[:,2*N:]-3+np.log(20/N)); U=np.concatenate([np.full((P,1),-3.),-3+np.cumsum(d,1)],1);return k,J,U
        p=rng.uniform(-1,1,(P,D)); g=runv(*dec(p)[:2],mode,dec(p)[2],30)
        for t in range(500):
            a,b,c=[p[rng.permutation(P)] for _ in range(3)]; Fw=rng.uniform(.3,.9,(P,1))
            tb=(g.argmax() if t%2 else None); base=p[g.argsort()[-40:]][rng.integers(0,40,P)]
            q=np.clip(np.where(rng.random((P,D))<.6,p+Fw*(base-p)+Fw*(b-c),p),-1,1)
            kk,JJ,UU=dec(q); G=runv(kk,JJ,mode,UU,30); G=np.where(np.isfinite(G),G,0); m=G>g; p[m]=q[m]; g[m]=G[m]
        i=g.argsort()[::-1][:1]; kk,JJ,UU=dec(p[g.argsort()[::-1]]); chk=runv(kk,JJ,mode,UU,300)
        np.set_printoptions(precision=4,suppress=True,linewidth=170)
        print(mode,N,'best',g.max(),'recheck',chk[0],'\n k',kk[0],'\n J',JJ[0],'\n U',UU[0],flush=True)
