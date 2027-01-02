from bv import *
# invariants entering S0; eps2[a][b]=epsilon^{ab}
def T():
    t={}
    R=range(2);Q=range(4)
    def acc(k,x,c=1): t[k]=add_(t.get(k,{}),x,c)
    for a in R: 
        acc('cg',prod(V('*','w',a),V('c'),V('w',a))); acc('cg',prod(V('*','wb',a),V('c'),V('wb',a)),-1)
    for A in Q:
        acc('cg',prod(V('*','mu',A),V('c'),V('mu',A)),-1); acc('cg',prod(V('*','mub',A),V('c'),V('mub',A)))
    for a in R:
        for A in Q:
            acc('w',prod(V('*','w',a),V('g',a,A),V('mu',A))); acc('wb',prod(V('*','wb',a),V('g',a,A),V('mub',A)))
    for A in Q:
        for C in Q:
            for a in R:
                for b in R:
                    if eps2[a][b] and A!=C:
                        acc('mu',prod(V('*','mu',A),chiU(A,C),V('g',a,C),V('w',b)),eps2[a][b])
                        acc('mub',prod(V('*','mub',A),chiU(A,C),V('g',a,C),V('wb',b)),eps2[a][b])
                        acc('cs',prod(V('*','c'),V('g',a,A),V('g',b,C),chiU(A,C)),eps2[a][b])
    for p,s in E4:
        A,C,E,G=p
        for a in R:
            for b in R:
                if eps2[a][b]:
                    if A<C: acc('chi',prod(V('*','X',A,C),V('g',a,E),V('la',b,G)),s*eps2[a][b])
                    acc('q',prod(V('g',a,A),V('g',b,C),V('*','mu',E),V('*','mub',G)),s*eps2[a][b])
    for a in R:
        for A in Q:
            for b in R:
                for d in R:
                    if eps2[b][d]:
                        acc('la',prod(V('*','la',a,A),sym('D',a,b),V('g',d,A)),eps2[b][d])
    # classical action
    for a in R:
        for b in R:
            for d in R:
                for f in R:
                    k=eps2[a][b]*eps2[d][f]
                    if k:
                        acc('DD',prod(sym('D',a,d),sym('D',b,f)),k)
                        acc('FD',prod(sym('F',a,d),sym('D',b,f)),k)
                        acc('FF',prod(sym('F',a,d),sym('F',b,f)),k)
                        acc('Dww',prod(sym('D',a,d),V('w',b),V('wb',f)),k)
    for a in R:
        for b in R:
            if eps2[a][b]:
                for A in Q:
                    acc('lmw',prod(V('la',a,A),V('mu',A),V('wb',b)),eps2[a][b])
                    acc('lmbw',prod(V('la',a,A),V('mub',A),V('w',b)),eps2[a][b])
                for p,s in E4:
                    acc('xxww',prod(chiU(p[0],p[1]),chiU(p[2],p[3]),V('w',a),V('wb',b)),s*eps2[a][b])
    for A in Q:
        for C in Q:
            if A!=C: acc('xmm',prod(chiL(A,C),V('mu',A),V('mub',C)))
    return t
t=T()
def inv(x): return pow(x%P,P-2,P)
def makeS0(d=1):
    co=dict(cg=1,w=1,wb=1,la=1,cs=1,mu=2,mub=-2,q=1,lmw=1,lmbw=1,Dww=1,chi=1,xmm=-1,xxww=inv(4),DD=d,FD=2*d,FF=d)
    S0={}
    for k,c in co.items(): S0=add_(S0,t[k],c)
    return S0
S0=makeS0(1)
if __name__=="__main__":
    assert not bracket(S0,S0); print("(S0,S0)=0 ok; Delta S0 =",Delta(S0))
    import random
    def rnd(par,n=6):
        r={}
        for _ in range(n):
            x=one
            for _ in range(3): x=mul(x,var(random.choice(B+F)))
            if x and parity(x)==par: r=add_(r,x,random.randrange(1,99))
        return r
    for _ in range(6):
        for pa in (0,1):
            x=rnd(pa,20)
            dd=lambda o: add_(bracket(S0,o),mul(V('gs'),Delta(o)),-1)
            assert not dd(dd(x))
            y=rnd(0,10)
            lhs=Delta(mul(x,y)); rhs=add_(mul(Delta(x),y),mul(x,Delta(y)),(-1)**pa); rhs=add_(rhs,bracket(x,y),(-1)**pa)
            assert lhs==rhs or not add_(lhs,rhs,-1), "Delta identity"
    print("delta^2=0 and Delta product identity ok")
