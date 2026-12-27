# real contraction map as an LP (theorem of 2612.19239), tested on known rules then the smallest generalised toric cases of 2408.04741
import numpy as np, itertools, time, sys
from scipy.sparse import coo_matrix
from scipy.optimize import linprog
METHOD='highs-ipm';TL=900
def decide(L,R,parties):
    """L,R: dict frozenset->coef; one party is the purifier 'O' (terms containing it complemented)"""
    P=frozenset(parties)
    def cl(D):
        o={}
        for s,c in D.items():
            s=frozenset(s); s=P-s if 'O' in s else s
            if s and c: o[s]=o.get(s,0)+c
        return o
    L,R=cl(L),cl(R); net={}
    for s,c in L.items(): net[s]=net.get(s,0)+c
    for s,c in R.items(): net[s]=net.get(s,0)-c
    L=[(s,c) for s,c in net.items() if c>0]; R=[(s,-c) for s,c in net.items() if c<0]
    l,r=len(L),len(R); 
    if l>13: return l,r,None,0
    t0=time.time(); n=2**l
    fixed={}
    for p in parties:
        x=0
        if p!='O':
            for i,(s,_) in enumerate(L): x|=(p in s)<<i
        y=[int(p!='O' and p in s) for s,_ in R]
        if x in fixed and fixed[x]!=y: return l,r,False,0
        fixed[x]=y
    E=[(x,x|(1<<i),L[i][1]) for x in range(n) for i in range(l) if not x>>i&1]; m=len(E); E=np.array(E)
    # vars f[x,v] then slack t[e,v]>=|df|
    nv=n*r; e=np.arange(m); I=[];J=[];V=[]
    for v in range(r):
        for sgn,off in((1,0),(-1,1)):
            row=(2*v+off)*m+e
            I+=[row,row,row];J+=[E[:,0]*r+v,E[:,1]*r+v,nv+e*r+v];V+=[np.full(m,sgn),np.full(m,-sgn),np.full(m,-1)]
        I+=[2*r*m+e];J+=[nv+e*r+v];V+=[np.full(m,R[v][1])]
    A=coo_matrix((np.concatenate(V),(np.concatenate(I),np.concatenate(J))),shape=((2*r+1)*m,nv+m*r)).tocsr()
    b=np.concatenate([np.zeros(2*r*m),E[:,2]])
    lo=np.zeros(nv+m*r);hi=np.concatenate([np.ones(nv),np.full(m*r,np.inf)])
    for x,y in fixed.items():
        for v in range(r): lo[x*r+v]=hi[x*r+v]=y[v]
    s=linprog(np.zeros(nv+m*r),A_ub=A,b_ub=b,bounds=np.c_[lo,hi],method=METHOD,options=dict(time_limit=TL))
    return l,r,{0:True,2:False}.get(s.status,s.message),round(time.time()-t0,1)
F=lambda *a:frozenset(a)
def gen(a1,a2,b,chi,pur='c'):
    """(a1,a2;b) conjecture; chi=(cA,cB,cC)"""
    nm=lambda t,i,n:t+str(i%n)
    ps=[nm('a',i,a1) for i in range(a1)]+[nm('b',i,a2) for i in range(a2)]+[nm('c',i,b) for i in range(b)]
    ren={ {'a':'a0','b':'b0','c':'c0'}[pur]:'O'}
    ps=[ren.get(p,p) for p in ps]
    blk=lambda t,i,k,n:[ren.get(nm(t,i+j,n),nm(t,i+j,n)) for j in range(k)]
    L={};R={}
    for i in range(a1):
      for j in range(a2):
        for k in range(b):
          c=blk('c',k,(b-1)//2,b)
          s=frozenset(blk('a',i,(a1+1)//2,a1)+blk('b',j,(a2+1)//2,a2)+c); L[s]=L.get(s,0)+1
          s=frozenset(blk('a',i,(a1-1)//2,a1)+blk('b',j,(a2-1)//2,a2)+c); R[s]=R.get(s,0)+1
    for t,n,x in(('a',a1,chi[0]),('b',a2,chi[1]),('c',b,chi[2])):
        s=frozenset(blk(t,0,n,n)); D=R if x>0 else L
        if x: D[s]=D.get(s,0)+abs(x)
    return L,R,ps
if __name__=='__main__':
    A='ABCO'
    print('MMI',decide({F('A','B'):1,F('A','C'):1,F('B','C'):1},{F('A'):1,F('B'):1,F('C'):1,F('A','B','C'):1},A))
    print('false: SA+SB+SC>=.. reversed MMI',decide({F('A'):1,F('B'):1,F('C'):1,F('A','B','C'):1},{F('A','B'):1,F('A','C'):1,F('B','C'):1},A))
    print('no-integer-map example -I3<=S23',decide({F('B','C'):1,F('A'):1,F('B'):1,F('C'):1,F('A','B','C'):1},{F('A','B'):1,F('A','C'):1,F('B','C'):1},A))
    for n in (5,7,9):   # dihedral rules (known true)
        ps=['r%d'%i for i in range(n)]+['O']; b=lambda i,k:frozenset(ps[(i+j)%n] for j in range(k))
        print('dihedral',n,decide({b(i,(n+1)//2):1 for i in range(n)},{**{b(i,(n-1)//2):1 for i in range(n)},b(0,n):1},ps),flush=True)
