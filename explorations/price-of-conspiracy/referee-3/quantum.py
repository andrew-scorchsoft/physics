"""Theorem J part 1. (a) q=2,4: full projectors from Pauli matrices, exact outcome distribution on Bell pairs, every
pair of representatives. (b) q=2,4,8: stim tableau sampling, every question pair. Rule tested straight from the statement."""
import numpy as np, itertools, stim, sys
POLY={1:3,2:7,3:11}
def field(k):
    q=2**k
    def mul(a,b):
        r=0
        while b:
            if b&1:r^=a
            a<<=1
            if a&q:a^=POLY[k]
            b>>=1
        return r
    M=np.array([[mul(a,b) for b in range(q)] for a in range(q)]); sq={M[a,a]:a for a in range(q)}
    def tr(a):
        s=0;z=a
        for _ in range(k): s^=z; z=M[z,z]
        assert s in(0,1); return s
    return q,M,sq,tr
def bits(t,k): return [(t>>i)&1 for i in range(k)]
def dense(k):
    q,M,sq,tr=field(k); D=q*q; Tr=np.array([tr(a) for a in range(q)]); idx=lambda a,b:a*q+b
    def T(u,w):
        a=(M[u[0],w[0]],M[u[0],w[1]]); b=(M[u[1],w[1]],M[u[1],w[0]]); X=np.zeros((D,D))
        for s in range(q):
            for t in range(q): X[idx(s^a[0],t^a[1]),idx(s,t)]=(-1)**(Tr[M[b[0],s]]+Tr[M[b[1],t]])
        return X
    V=[(a,b) for a in range(q) for b in range(q)]; NZ=V[1:]
    PA={};PB={}
    for u in NZ:
        A={w:(-1)**Tr[M[M[u[0],u[1]],M[w[0],w[1]]]]*T(u,w) for w in V}
        for al in V: PA[u,al]=sum((-1)**(Tr[M[al[0],w[0]]]^Tr[M[al[1],w[1]]])*A[w] for w in V)/D
    for w in NZ:
        B={u:T(u,w) for u in V}
        for be in V: PB[w,be]=sum((-1)**(Tr[M[be[0],u[0]]]^Tr[M[be[1],u[1]]])*B[u] for u in V)/D
    for P in (PA,PB):
        for s in NZ:
            assert np.allclose(sum(P[s,o] for o in V),np.eye(D))
            for o in V: assert np.allclose(P[s,o]@P[s,o],P[s,o]) and np.isclose(np.trace(P[s,o]),1) and np.allclose(P[s,o],P[s,o].T)
    bad=0;minI=9
    for u in NZ:
        for w in NZ:
            R=sq[M[M[u[0],u[1]],M[w[0],w[1]]]]; p=np.array([[np.sum(PA[u,al]*PB[w,be])/D for be in V] for al in V])
            for i,al in enumerate(V):
                for j,be in enumerate(V):
                    if M[al[0],w[0]]^M[al[1],w[1]]^M[be[0],u[0]]^M[be[1],u[1]]!=R: bad=max(bad,abs(p[i,j]))
            z=p[p>1e-12]; I=2*2*k-(-(z*np.log2(z)).sum()); minI=(I if minI==9 else minI); assert np.isclose(I,minI)
    print(f"q={q}: dense, all {len(NZ)**2} vector pairs, losing probability max {bad:.1e}, I(a:b)={minI:.4f} bits, n/2={k}")
def stab(k,shots):
    q,M,sq,tr=field(k); n=2*k; dual=[ [tr(M[1<<i,b]) for i in range(k)] for b in range(q)] # Z^b in the bit basis
    def P(u,w):
        a=bits(M[u[0],w[0]],k)+bits(M[u[0],w[1]],k); b=dual[M[u[1],w[1]]]+dual[M[u[1],w[0]]]
        x=stim.PauliString(n); z=stim.PauliString(n)
        for i in range(n):
            if a[i]:x[i]='X'
            if b[i]:z[i]='Z'
        r=x*z; assert r.sign in(1,-1); return r
    pts=[(1,i) for i in range(q)]+[(0,1)]; bas=[(1<<i,0) for i in range(k)]+[(0,1<<i) for i in range(k)]
    # solve Tr(alpha.w)=bit on a basis: table
    def solve(val):
        out=[]
        for h in (0,1):
            v=val[h*k:(h+1)*k]; out.append(next(a for a in range(q) if [tr(M[a,1<<i]) for i in range(k)]==v))
        return out
    loss=0;tot=0
    for u in pts:
        for w in pts:
            for _ in range(shots):
                S=stim.TableauSimulator(); S.h(*range(n)); [S.cnot(i,n+i) for i in range(n)]
                va=[];vb=[]
                for e in bas:
                    o=P(u,e); va.append(int(S.measure_observable(o+stim.PauliString(n)))^tr(M[M[u[0],u[1]],M[e[0],e[1]]]))
                for e in bas: vb.append(int(S.measure_observable(stim.PauliString(n)+P(e,w))))
                al=solve(va);be=solve(vb); R=sq[M[M[u[0],u[1]],M[w[0],w[1]]]]
                loss+=(M[al[0],w[0]]^M[al[1],w[1]]^M[be[0],u[0]]^M[be[1],u[1]])!=R; tot+=1
    print(f"q={q}: stim, {tot} rounds over all {len(pts)**2} question pairs, losses {loss}")
dense(1);dense(2);stab(1,50);stab(2,30);stab(3,15)
