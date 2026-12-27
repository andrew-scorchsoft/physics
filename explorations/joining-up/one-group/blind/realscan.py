"""Real forms (V=Vbar on Sub): rational existence with monomials in e_i(V), e_i(V*), degree<=D, z-odd reps. mod p."""
from modscan import *
def rl(D,parity):
    gens=[(k,i) for i in range(1,D+1) for k in (0,1)]; out=[];seen=set()
    def rec(s,rem,cur):
        if cur and sum(i for _,i in cur)%2==parity:
            m=tuple(sorted(cur))
            if m not in seen:
                d=tuple(sorted((1-k,i) for k,i in m)); seen.update([m,d])
                if d!=m: out.append(m)
        for j in range(s,len(gens)):
            if gens[j][1]<=rem: rec(j,rem-gens[j][1],cur+[gens[j]])
    rec(0,D,[]); return out
def rtest(Vw,D,parity=1,grade=None,Efun=None):
    L=rl(D,parity); pts=Pts(len(L)+15); e=[]
    for k in (0,1):
        E=[np.ones(pts.n,dtype=np.int64)]+[np.zeros(pts.n,dtype=np.int64) for _ in range(D)]
        for w in Vw:
            x=pts.ev(w,k)
            for i in range(D,0,-1): E[i]=(E[i]+E[i-1]*x)%p
        e.append(E)
    def val(m):
        r=np.ones(pts.n,dtype=np.int64)
        for k,i in m: r=r*e[k][i]%p
        return r
    A=np.array([(val(m)-val([(1-k,i) for k,i in m]))%p for m in L]); Ev=Eval(pts)
    r0=nmod_mat(len(L),pts.n,A.ravel().tolist(),p).rank(); r1=nmod_mat(len(L)+1,pts.n,A.ravel().tolist()+Ev.tolist(),p).rank()
    return r0==r1,r0,len(L)
if __name__=="__main__":
    s=sm(1,1,0); W=s+F5+F10; V=lor(1,0,W)+lor(0,1,neg(W))
    for D in (1,3,5,7,9): 
        t=time.time(); print("n64 5+10+1 D",D,rtest(V,D),round(time.time()-t,1),flush=True)
