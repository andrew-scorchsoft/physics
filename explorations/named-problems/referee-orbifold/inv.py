from scan import *
from smith import smith
def fixed_all(Ms):
    A=np.vstack([np.array((M-sp.eye(10)).tolist(),dtype=object) for M in Ms])
    U,S,V=smith(A); r=sum(S[k,k]!=0 for k in range(10)); return V[:,r:]
def sub_trivial(V,chars):   # sublattice of span V where all chars (Fractions) trivial; brute HNF via kernel
    r=V.shape[1]; D=4; rows=[[int(c*D) for c in ch]+[D if a==b else 0 for b in range(len(chars))] for a,ch in enumerate(chars)]
    U,S,W=smith(np.array(rows,dtype=object)); rk=sum(S[k,k]!=0 for k in range(min(S.shape)))
    B_=W[:r,rk:]; return V.dot(B_)
def disc(V):
    Gk=V.T.dot(Gf).dot(V); Gi=inv(Gk); r=len(Gk)
    S={tuple([F(0)]*r)}; fr_=list(S)
    while fr_:
        nf=[]
        for s in fr_:
            for a in range(r):
                t=tuple((x+y)%1 for x,y in zip(s,Gi[:,a]))
                if t not in S: S.add(t); nf.append(t)
        fr_=nf
    from collections import Counter
    c=Counter(); 
    for s in S:
        s_=np.array(s,dtype=object); o=max(x.denominator for x in s); o=math.lcm(*[x.denominator for x in s]); c[(o,str(s_.dot(Gk).dot(s_)%2))]+=1
    return Gk.astype(int).tolist(),len(S),dict(c)
if __name__=='__main__':
    V0=fixed_all([Mi,Mj]); print('K^Q8',disc(V0))
    for n in (0,2,8,10,17,19,20,21,22,23,25,31):
        x=sols[n]; ch=[[Lift(M,a).s(V0[:,b]) for b in range(3)] for M,a in ((Mi,x[:10]),(Mj,x[10:]))]
        Vp=sub_trivial(V0,ch); print(n,[[str(t) for t in c] for c in ch],disc(Vp))
