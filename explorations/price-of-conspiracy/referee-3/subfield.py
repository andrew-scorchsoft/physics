"""q=r^2: explicit classical strategy for Q(q), checked against the ORIGINAL rule alpha.w + beta.u = sqrt(u1u2w1w2).
L=F_{q^2}=K+K*th, th^2=th+d. Norm N(u1+u2 th)=u1^2+u1u2+d u2^2, so on norm-1 representatives
sqrt(u1u2)=1+u1+sqrt(d)u2=1+l(u). Alice's form w->Tr(a u^{-r} w), Bob's u->Tr(a^r w^r u); good iff Tr_{L/F_r}(a u^{-r}w)=1."""
import sys, numpy as np
POLY={2:7,4:19,6:67,8:285}
for k in (2,4,6,8):
    q=1<<k; r=1<<(k//2)
    ex=[0]*(2*q); lg=[0]*q; x=1
    for i in range(q-1):
        ex[i]=ex[i+q-1]=x; lg[x]=i; x<<=1
        if x&q: x^=POLY[k]
    m=lambda a,b: ex[lg[a]+lg[b]] if a and b else 0
    sq={m(a,a):a for a in range(q)}
    d=next(d for d in range(1,q) if all(m(t,t)^t^d for t in range(q)))
    def mul(X,Y):
        c=m(X[1],Y[1]); return (m(X[0],Y[0])^m(c,d), m(X[0],Y[1])^m(X[1],Y[0])^c)
    def pw(X,e):
        R=(1,0)
        while e:
            if e&1:R=mul(R,X)
            X=mul(X,X); e>>=1
        return R
    Tr=lambda X:X[1]   # x + x^q = u2, since th+th^q=1
    pts=[]
    for u in [(1,i) for i in range(q)]+[(0,1)]:
        nn=m(u[0],u[0])^m(u[0],u[1])^m(d,m(u[1],u[1])); s=ex[(q-1-lg[sq[nn]])%(q-1)]; pts.append((m(u[0],s),m(u[1],s)))
    N=q+1; th=(0,1); l=lambda u:u[0]^m(sq[d],u[1])
    rng=np.random.default_rng(0); best=0; al_=None; cands=[(int(a),int(b)) for a,b in rng.integers(0,q,(40000 if q<300 else 1,2))]
    if q<=16: cands=[(a,b) for a in range(q) for b in range(q)]
    fr=[e for e in range(q) if pw((e,0),r)==(e,0)]
    for a in cands[:4000]:
        n=0
        for y in pts:
            z=mul(a,y); n+=Tr(z)^Tr(pw(z,r))==1
        if n>best: best=n; A=a
    # turn into alpha, beta in K^2: form w->Tr(c w) has coefficients (Tr(c),Tr(c th)); add l(w)*(1+l(u)) to Alice, l(u) to Bob
    al={};be={}
    for u in pts:
        c=mul(A,pw(u,(-r)%(q+1))); f=1^l(u); al[u]=(Tr(c)^f, Tr(mul(c,th))^m(f,sq[d]))
        c=mul(pw(A,r),pw(u,r)); be[u]=(Tr(c)^1, Tr(mul(c,th))^sq[d])
    wins=sum((m(al[u][0],w[0])^m(al[u][1],w[1])^m(be[w][0],u[0])^m(be[w][1],u[1]))==sq[m(m(u[0],u[1]),m(w[0],w[1]))] for u in pts for w in pts)
    print(f"q={q} r={r}: raw-rule wins {wins}/{N*N} = {wins/N/N:.5f}; per row {wins/N}; proved guarantee {(r+1)/N:.5f}; 2^(-n/4)={1/r:.5f}")
