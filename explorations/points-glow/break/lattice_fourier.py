"""INFINITE cubic lattice Z^4 (density 1) with the link rule, links kept out to time length T. Translation invariant, so
crystal momentum is conserved exactly. Links of Z^4 = future integer vectors of norm 1, plus primitive null vectors (see REPORT).
What(k)=max(0,s(k)), s(k)=2A sum_v sin(k.v) c(v). w=<What>. Rate per site for phi^n (times g^2/n!) = <What(k1)..What(k_n)> with sum k=0 mod 2pi."""
import numpy as np,sys
from math import gcd
A=1/(2*np.pi*np.sqrt(6))
def links(T):
    R=int(T)+1;g=np.arange(-R,R+1);x,y,z=np.meshgrid(g,g,g,indexing='ij');r2=(x*x+y*y+z*z).ravel();v=np.c_[x.ravel(),y.ravel(),z.ravel()]
    out=[]
    for s in(0,1):
        t=np.sqrt(r2+s).round().astype(int);k=(t*t==r2+s)&(t<=T)&(t>0)
        q=np.c_[t[k],v[k]]
        if s==0:q=q[np.gcd.reduce(q,axis=1)==1]
        out.append(q)
    return np.concatenate(out),len(out[0]),len(out[1])
# brute-force check of the link list out to t=5
T0=5;g=np.arange(-T0,T0+1);P=np.array([(t,a,b,c) for t in range(1,T0+1) for a in g for b in g for c in g if a*a+b*b+c*c<=t*t]);S=set(map(tuple,P))
bf=set()
for v in P:
    d=v-P;ok=((d[:,0]>0)&((d[:,1:]**2).sum(1)<=d[:,0]**2)).any()
    if not ok:bf.add(tuple(v))
q,_,_=links(T0);print('links t<=5: brute',len(bf),'formula',len(q),'same',bf==set(map(tuple,q)))
rng=np.random.default_rng(3)
def s(k,v,c):
    o=np.zeros(len(k))
    for i in range(0,len(k),500):o[i:i+500]=2*A*(np.sin(k[i:i+500]@v.T)@c)
    return o
for cut in('sharp','gauss'):
  for T in(4,8,16,32,64):
    v,n0,n1=links(T if cut=='sharp' else min(2.2*T,100));c=np.ones(len(v)) if cut=='sharp' else np.exp(-(v[:,0]/T)**2)
    M=40000 if len(v)<20000 else 12000
    k=rng.uniform(-np.pi,np.pi,(4,M,4));w=lambda x:np.maximum(s(x,v.astype(float),c),0)
    W1,W2,W3=w(k[0]),w(k[1]),w(k[2]);w3=w(-k[0]-k[1]);w4=w(-k[0]-k[1]-k[2]);m=np.mean([W1,W2,W3]);
    a=W1*W2*w3;b=W1*W2*W3*w4
    print(f"{cut} T={T} links null {n0} norm1 {n1} | w={m:.4f} bound={A*np.sqrt((c*c).sum()/2):.4f} | rate/contact phi3 {a.mean()/m**3:.3f}+-{a.std()/M**.5/m**3:.3f} phi4 {b.mean()/m**4:.3f}+-{b.std()/M**.5/m**4:.3f} | rate phi4 {b.mean():.3e} | per site",flush=True)
