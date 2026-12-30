from transfer import *
rng=np.random.default_rng(3)
for name,ms in (('triangle',(30,40,50,60,68)),('boomerang',(2,3,4,5,6,6.8))):
    for m in ms:
        B=Bg(float(m)); y=B.to(vecf(B.a,B.b,**trial(name,B.a,B.b))); X=B.E@y
        X2=X+B.Q.Gauge@rng.normal(size=B.g.shape[1])*np.abs(y).max()
        n=-(X@B.Q.W@X);n2=-(X2@B.Q.W@X2)
        # is trial's quotient a genuine spectral statement: expand in physical eigenmodes
        ev=B.Q.physical()*B.F.L2; c=B.Q.vec.T@B.K@y; w=c**2/(y@B.K@y)
        print(name,m,'gauge change of numerator %.1e'%abs(n2/n-1),'sum weights %.12f'%w.sum(),'quotient from modes %.10f direct %.10f'%(w@ev,B.quot(y)),'overlap with lowest %.4f'%w[0], 'n below -4:',(ev<-4).sum())
