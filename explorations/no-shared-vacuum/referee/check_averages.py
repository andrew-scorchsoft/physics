"""Do the three averages of F(L) agree, for nasty F?  D = 3 and 4.  Exact L^2, no large-r approximation.
A: tau in [0.8,1.2], B: sigma in [0.5,2], rapidity uniform on [M,2M], direction uniform.
Also: the draft's own version, B = future shell round 0'=(0,1,0..) keeping only points spacelike to 0."""
import numpy as np
rng=np.random.default_rng(1)
def dirs(n,D):
    v=rng.normal(size=(n,D-1)); return v/np.linalg.norm(v,axis=1)[:,None]
def coscomp(n,m):                       # 1-cos(theta), computed without cancellation
    return 0.5*((n-m)**2).sum(1)
def L2(k1,t1,r1,n1,k2,t2,r2,n2):
    q=coscomp(n1,n2); p=2-q; s=r1+r2; d=r1-r2
    if k1=='A' and k2=='A': return -t1**2-t2**2+t1*t2*(np.cosh(d)*p+np.cosh(s)*q)
    if k1=='B' and k2=='B': return t1**2+t2**2+t1*t2*(np.cosh(s)*q-np.cosh(d)*p)
    return -t1**2+t2**2+t1*t2*(np.sinh(s)*q-np.sinh(d)*p)       # A,B
def samp(k,N,M,D):
    return (k,rng.uniform(.8,1.2,N) if k=='A' else rng.uniform(.5,2,N),rng.uniform(M,2*M,N),dirs(N,D))
# formula test against raw coordinates
for a in 'AB':
  for b in 'AB':
    if a=='B' and b=='A': continue
    x=samp(a,1000,1,4);y=samp(b,1000,1,4)
    c=lambda z:(z[1]*(np.cosh(z[2]) if z[0]=='A' else np.sinh(z[2])),(z[1]*(np.sinh(z[2]) if z[0]=='A' else np.cosh(z[2])))[:,None]*z[3])
    (t,X),(u,Y)=c(x),c(y); assert np.allclose(((X-Y)**2).sum(1)-(t-u)**2,L2(*x,*y),atol=1e-8)
step=rng.choice([-1.,1.],size=4_000_000)
Fs={'sign sin(log L)':lambda l:np.sign(np.sin(l)),'sign sin(7 log L)':lambda l:np.sign(np.sin(7*l)),
    'random steps, width 0.05':lambda l:step[np.clip((l*20).astype(int),0,step.size-1)],
    'log L > median-ish 1.45M':None}
N=4_000_000
for D in (3,4):
  for M in (5,20,80,170):
    out={}
    for a,b in ('AA','AB','BB'):
      l2=L2(*samp(a,N,M,D),*samp(b,N,M,D)); ok=l2>0
      l=.5*np.log(np.where(ok,l2,1)); out[a+b]=(1-ok.mean(),l,ok)
    print(f"D={D} M={M}: not spacelike",*(f"{k} {v[0]:.1e}" for k,v in out.items()))
    for nm,F in Fs.items():
      if F is None: F=lambda l:(l>1.45*M)*1.
      m=[(F(v[1])*v[2]).mean() for v in out.values()]
      print(f"   {nm:26s} AA {m[0]:+.4f} AB {m[1]:+.4f} BB {m[2]:+.4f}  AA+BB-2AB {m[0]+m[2]-2*m[1]:+.4f}")
# total variation of log L from histograms on bins of width 0.1 (F may be any function of the bin)
print("binned total variation between laws of log L (noise floor in brackets)")
for D in (3,4):
  for M in (5,20,80,170):
    h=[]
    for a,b in ('AA','AB','BB','AA'):
      l2=L2(*samp(a,N,M,D),*samp(b,N,M,D)); l=.5*np.log(l2[l2>0]); h.append(np.histogram(l,bins=np.arange(-20,2*M+5,.1))[0]/N)
    tv=lambda p,q:.5*abs(p-q).sum()
    print(f"  D={D} M={M}: AA/AB {tv(h[0],h[1]):.4f}  AB/BB {tv(h[1],h[2]):.4f}  AA/BB {tv(h[0],h[2]):.4f}  [{tv(h[0],h[3]):.4f}]  M*TV(AA,BB) {M*tv(h[0],h[2]):.2f}")
