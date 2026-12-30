"""8 supercharges: every Conway element g and every M whose primitive M-th roots have multiplicity >=2 (>=4 for M=2) gives a heterotic T^4 point
with right angles (1/M,1/M) and no extra massless vectors (flip lemma, MAX.md).  List k and failing fraction.  usage: conway8.py seconds out.json"""
import numpy as np, sys, os, time, json
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from math import gcd, lcm
from fractions import Fraction as F
phi=lambda n:sum(gcd(i,n)==1 for i in range(1,n+1))
def kof(S,N): return next(k for k in range(1,N+1) if N%k==0 and all(x in S for x in range(0,N,k)))
def analyse(e,M):     # e: order -> multiplicity of each primitive root
    N=1
    for d in e: N=lcm(N,d)
    need=2 if M>2 else 4
    L={0}
    for d,c in e.items():
        for i in range(d):
            if gcd(i,d)==1:
                mult=c-(need if d==M and i in (1%M,M-1) else 0)
                if mult>0: L.add(i*N//d)
    a=N//M;S={(x+y)%N for x in L for y in (0,a,-a)}
    return N,kof(S,N),F(N-len(S),N)
if __name__=='__main__':
    from leech import G,name
    shapes=set();t0=time.time();rng=np.random.default_rng(11);GG=np.array(G);B=500
    W=np.repeat(np.eye(24)[None],B,0)
    for _ in range(40): W=np.round(W@GG[rng.integers(len(GG),size=B)]*8)/8
    while time.time()-t0<float(sys.argv[1]):
        for _ in range(2): W=np.round(W@GG[rng.integers(len(GG),size=B)]*8)/8
        P=np.repeat(np.eye(24)[None],B,0);tr=[]
        for k in range(1,85): P=np.round(P@W*8)/8;tr.append(np.trace(P,axis1=1,axis2=2))
        tr=np.round(np.array(tr)).astype(int).T
        for t0_ in {tuple(r) for r in tr}:
            for s in (1,-1):
                t=[x*(s if k%2==0 else 1) for k,x in enumerate(t0_)]
                N=next((k for k in range(1,85) if t[k-1]==24),None)
                if N is None: continue
                for kk in [k for k in range(1,N+1) if N%k==0]:
                    n=N//kk;m={}
                    for a in range(1,n+1):
                        if n%a==0: m[a]=(t[kk*a-1]-sum(x*m[x] for x in m if a%x==0))//a
                    shapes.add(tuple(sorted((int(a),int(c)) for a,c in m.items() if c)))
    json.dump(sorted(shapes),open(sys.argv[2],'w'));print('Frame shapes found',len(shapes),'(Co0 has 167 classes, 160 shapes)')
    rows=[]
    for f in shapes:
        m=dict(f);N=1
        for a in m:N=lcm(N,a)
        e={d:sum(c for a,c in m.items() if a%d==0) for d in range(1,N+1) if N%d==0};e={d:c for d,c in e.items() if c}
        for M in e:
            if M>1 and e[M]>=(2 if M>2 else 4):
                n,k,fr=analyse(e,M);rows.append((k,n,str(fr),M,name(m),str(e)))
    rows.sort(key=lambda r:(-r[0],-r[1]))
    for r in rows[:25]: print(r)
    json.dump(rows,open(sys.argv[2]+'.rows','w'))
