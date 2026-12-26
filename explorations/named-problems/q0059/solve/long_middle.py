"""Second method (transfer matrix over middle elements, state = capped interval sizes) for W(m,b,m).
Checks three.cpp, and follows b far into the regime where a typical pair has many elements between it.
Predicted growth per middle element: max over bipartite graphs E on m+m vertices of |I(E;z)|, I = independence polynomial."""
import numpy as np, sys, itertools
def shift(V,cells):
    for ax in cells:                       # t -> min(t+1,4) along axis ax
        V=np.moveaxis(V,ax,0); U=np.empty_like(V); U[0]=0; U[1:4]=V[0:3]; U[4]=V[3]+V[4]; V=np.moveaxis(U,0,ax)
    return V
def run(m,be,bmax,full=True,mode=0):
    z=np.exp(-2j*np.pi*be); f=np.array([[1+z,z][mode],z**-9,z**16,z**-8,1] if full else [[1+z,z][mode],1,1,1,1])
    V=np.zeros((5,)*(m*m),complex); V[(0,)*(m*m)]=1; sc=0.; out=[]
    subs=[s for r in range(m+1) for s in itertools.combinations(range(m),r)]
    c0=2*(1+z)**m-1
    for b in range(1,bmax+1):
        N=c0*V
        for P in subs[1:]:
            for Q in subs[1:]: N=N+z**(len(P)+len(Q))*shift(V,[x*m+y for x in P for y in Q])
        M=abs(N).max(); V=N/M; sc+=np.log2(M); T=V
        for _ in range(m*m): T=np.tensordot(T,f,axes=([0],[0]))
        out.append(sc+np.log2(abs(T)))
    return out
def best(m,be):
    z=np.exp(-2j*np.pi*be); bm=0
    for bits in range(1<<(m*m)):
        s=0
        for S in range(1<<m):
            nb=0
            for x in range(m):
                if S>>x&1: nb|=(bits>>(m*x))&((1<<m)-1)
            s+=z**bin(S).count('1')*(1+z)**(m-bin(nb).count('1'))
        bm=max(bm,abs(s))
    return np.log2(bm)
if __name__=="__main__":
    for m,B in ((2,400),(3,24)):
        for be in (0.36,0.40,0.45,0.48,0.54,0.61):
            z=np.exp(-2j*np.pi*be); L=run(m,be,B); l=run(m,be,B,False); P=run(m,be,B,True,1)
            pub=2*m*np.log2(abs(1+z)); idx=[4,B//4-1,B//2-1,B-1]
            print("m=%d beta/pi %.2f  log2|W| at b=%s: full %s | bottom always below top %s | link action %s | last slope full %.3f, predicted %.3f, published %.3f"%(m,be,[i+1 for i in idx],["%.1f"%L[i] for i in idx],["%.1f"%P[i] for i in idx],["%.1f"%l[i] for i in idx],(L[-1]-L[B//2-1])/(B-B//2),best(m,be),pub),flush=True)
