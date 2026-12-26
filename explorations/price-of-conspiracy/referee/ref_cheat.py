"""Named cheating strategies at larger D, compared with the trivial value E|L|/d."""
import numpy as np, itertools, math
rng=np.random.default_rng(5)
def subs(m,q): return [J for k in range(q+1) for J in itertools.combinations(range(m),k)]
def subcube(D,m,q,eta,n):
    # A=B={u: u=1 on a basis e_1..e_D of T}. One element per coset. Win iff z = chi_c on the basis, c in L.
    c=rng.integers(0,2,(n,m,D),dtype=np.int8);g=rng.normal(size=(n,m))
    G=np.einsum('nm,nmD->nD',g,1-2*c.astype(float));z=(G<0)^(rng.random((n,D))<eta)
    pw=1<<np.arange(D);zz=z@pw;cb=c@pw;w=np.zeros(n,bool);Ls=[]
    for J in subs(m,q):
        s=np.bitwise_xor.reduce(cb[:,list(J)],1) if J else np.zeros(n,int); w|=(s==zz);Ls.append(s)
    L=np.sort(np.array(Ls[:]),0)[:, :2000];return w.mean(),(1+(np.diff(L,axis=0)!=0).sum(0)).mean()/2**D,w.sum()
def whtb(f):
    h=1;n,d=f.shape;f=f.astype(np.float32)
    while h<d:
        f=f.reshape(n,-1,2,h);f=np.stack([f[:,:,0]+f[:,:,1],f[:,:,0]-f[:,:,1]],2).reshape(n,d);h*=2
    return f
def linear(D,m,q,eta,n,v,quad=False):
    # each picks the coset element with the largest overlap with a shared direction v
    d=2**D;t=np.arange(d);P=np.array([[bin(a&b).count('1')&1 for b in t] for a in t]);chi=1-2*P
    win=0;dist=0
    for _ in range(n//2000):
        c=rng.integers(0,d,(2000,m));g=rng.normal(size=(2000,m))
        z=np.sign(np.einsum('nm,nmt->nt',g,chi[c]))*np.where(rng.random((2000,d))<eta,-1,1)
        u=rng.choice([-1,1],size=(2000,d))
        a=whtb(u*v).argmax(1);b=whtb(u*z*v).argmax(1);s=a^b;S=[]
        for J in subs(m,q): S.append(np.bitwise_xor.reduce(c[:,list(J)],1) if J else np.zeros(2000,int))
        S=np.array(S);win+=(S==s).any(0).sum();L=np.sort(S,0);dist+=(1+(np.diff(L,axis=0)!=0).sum(0)).sum()
    return win/n,dist/n/d,win
print("strategy D m q eta: win rate, E|L|/d, ratio, wins counted")
for D,m,q in[(8,4,1),(8,8,1),(8,8,2),(8,64,1),(12,12,1),(12,12,2),(14,14,2),(14,64,1)]:
    w,l,k=subcube(D,m,q,.1,400000 if m>20 or q>1 else 2000000);print("subcube",D,m,q,.1,f"{w:.5f} {l:.5f} {w/l:.2f} {k}")
for D,m,q in[(6,6,1),(6,24,1),(8,8,1),(8,8,2),(8,64,1)]:
    for nm,v in(("majority",np.ones(2**D)),("gaussian",rng.normal(size=2**D)),("sparse",(np.arange(2**D)<3*D)*1.0)):
        w,l,k=linear(D,m,q,.1,100000,v);print(nm,D,m,q,.1,f"{w:.5f} {l:.5f} {w/l:.2f} {k}")
