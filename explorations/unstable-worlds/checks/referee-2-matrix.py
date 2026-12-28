"""Referee 2. Turns the exact operator into a 12 x 12 (and a 3 x 3) matrix on the physical modes, and checks the structure. A few seconds. Standard library only.
Every check is an identity in A1,A2,A3 (f1,f2 obey only the three linear Einstein equations for f1^2,f2^2,f1f2)."""
import importlib.util,os
def load(n):
    s=importlib.util.spec_from_file_location(n.replace('-','_'),os.path.join(os.path.dirname(os.path.abspath(__file__)),n+'.py')); m=importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
o=load('referee-2-operator'); add,mul,sc,con,mon,Fr=o.add,o.mul,o.sc,o.con,o.mon,o.Fr
def inv(p): (k,v),=p.items(); return {tuple(-x for x in k):1/v}            # monomials only
def psum(L):
    r={}
    for x in L: r=add(r,x)
    return r
def matmul(X,Y):
    return [[psum(mul(X[i][k],Y[k][j]) for k in range(len(Y)) if X[i][k] and Y[k][j]) for j in range(len(Y[0]))] for i in range(len(X))]
# the fluxes as the paper solves them: f1^2,f2^2,f1 f2 in terms of A
def pw(i,n): return mon(*[n if j==i else 0 for j in range(3)],0,0)
def lc(*t): return psum(sc(mon(a,b,c,0,0),v) for v,a,b,c in t)
Q1=mul(sc(mon(1,-1,-1,0,0),Fr(2,3)),lc((1,0,2,0),(-5,2,0,0),(1,0,0,2),(-6,0,1,1),(12,1,1,0),(12,1,0,1)))
Q2=mul(sc(mon(-1,1,-1,0,0),Fr(2,3)),lc((1,2,0,0),(-5,0,2,0),(1,0,0,2),(-6,1,0,1),(12,1,1,0),(12,0,1,1)))
Q3=mul(sc(mon(-1,-1,-1,0,0),Fr(1,3)),lc((5,4,0,0),(5,0,4,0),(-12,3,1,0),(-12,1,3,0),(-2,2,2,0),(-12,3,0,1),(-12,0,3,1),(6,2,1,1),(6,1,2,1),(-6,1,1,2),(12,1,0,3),(12,0,1,3),(-5,0,0,4)))
SIG=add(mul(Q3,Q3),mul(Q1,Q2),-1)
def onshell(p):
    """replace f1^2,f1 f2,f2^2 ; leaves degree 0 or 1 in f (f1^2 f2^2 -> Q1 Q2)"""
    r={}
    for k,v in p.items():
        a,b=k[3],k[4]; t={(k[0],k[1],k[2],0,0):v}
        while a>=2: t=mul(t,Q1); a-=2
        while b>=2: t=mul(t,Q2); b-=2
        if a and b: t=mul(t,Q3); a=b=0
        r=add(r,mul(t,mon(0,0,0,a,b)))
    return r
def divides(p):
    """is the Laurent polynomial p (no f) a multiple of SIG?  exact division, lexicographic"""
    if not p: return True
    q=dict(p); s=SIG; ls=max(s)
    for _ in range(20000):
        if not q: return True
        l=max(q); c=q[l]/s[ls]; q=add(q,mul({tuple(x-y for x,y in zip(l,ls)):c},s),-1)
        if q and min(k[0] for k in q)<min(k[0] for k in p)-40: return False
    return False
def zero(p):
    """'id' if p=0 from the linear Einstein equations alone, 'curve' if it also needs Sigma=0, else False"""
    q=onshell(p)
    if not q: return 'id'
    pr={}
    for k,v in q.items(): pr.setdefault(k[3:],{})[k[:3]+(0,0)]=v
    if set(pr)=={(0,0)}: return 'curve' if divides(pr[0,0]) else False
    # linear in f: a f1+b f2=0 on the curve iff a Q1+b Q3=0 and a Q3+b Q2=0
    a,b=pr.get((1,0),{}),pr.get((0,1),{})
    return 'curve' if divides(add(mul(a,Q1),mul(b,Q3))) and divides(add(mul(a,Q3),mul(b,Q2))) else False
def coord(T,B):
    r=[T.get(k,{}) for k,_ in B]; S={}
    for (k,b),x in zip(B,r):
        if x: S=o.tadd(S,o.tsc(b,x))
    assert o.tadd(S,T,-1)=={}; return r
def sector(eps,fns=range(8)):
    bt=o.raw(2,1,eps,fns); bc=o.raw(3,0,-eps,fns); b1=o.raw(1,0,-eps,fns); b2=o.raw(2,0,eps,fns)
    im=[o.op(t,{}) for _,t in bt]+[o.op({},c) for _,c in bc]; n=len(im)
    T=lambda X:[list(r) for r in zip(*X)]
    return dict(names=[k for k,_ in bt+bc],nt=len(bt),n=n,bt=bt,bc=bc,b1=b1,M=T([coord(x[0],bt)+coord(x[1],bc) for x in im]),
        C1=T([coord(x[2],b1) for x in im]),C2=T([coord(x[3],b2) for x in im]),E0=T([[x[4].get((f,),{}) for f in fns] for x in im]))
def norm(S):
    """N(h,c)=|h|^2+(tr h)^2/3+|c|^2/3 in the raw basis"""
    n,nt=S['n'],S['nt']; N=[[{} for _ in range(n)] for _ in range(n)]
    for i in range(nt):
        for j in range(nt):
            a,b=S['bt'][i][1],S['bt'][j][1]; N[i][j]=add(o.ip(a,b),sc(o.ip(o.tr(a,0,1),o.tr(b,0,1)),Fr(1,3)))
    for i in range(nt,n):
        for j in range(nt,n): N[i][j]=sc(o.ip(S['bc'][i-nt][1],S['bc'][j-nt][1]),Fr(1,3))
    return N
def solve(rows,cols):
    """rows: constraint rows; eliminates the given pivot columns with monomial pivots -> list {col:row expression}"""
    rows=[list(r) for r in rows]; piv={}
    for r,c in enumerate(cols):
        k=next((i for i in range(r,len(rows)) if len(rows[i][c])==1),None); assert k is not None,(c,[rows[i][c] for i in range(r,len(rows))])
        rows[r],rows[k]=rows[k],rows[r]; iv=inv(rows[r][c]); rows[r]=[mul(iv,x) for x in rows[r]]
        for i in range(len(rows)):
            if i!=r and rows[i][c]: f=rows[i][c]; rows[i]=[add(x,mul(f,y),-1) for x,y in zip(rows[i],rows[r])]
        piv[c]=r
    return rows,piv
def physical(S,pc2,pc1):
    """K (raw x free), free indices, constraints left over (must vanish), P with M K=K P"""
    r2,p2=solve(S['C2'],pc2); left=[x for r in r2[len(pc2):] for x in r]; n=S['n']
    r1=S['C1']
    for c,k in p2.items(): r1=[[add(x,mul(r[c],y),-1) for x,y in zip(r,r2[k])] for r in r1]
    r1,p1=solve(r1,pc1); left+=[x for r in r1[len(pc1):] for x in r]
    free=[i for i in range(n) if i not in p1 and i not in p2]; K=[[{} for _ in free] for _ in range(n)]
    for j,f in enumerate(free): K[f][j]=con(1)
    for c,k in p1.items():
        for j,f in enumerate(free): K[c][j]=sc(r1[k][f],-1)
    for c,k in p2.items():
        for j,f in enumerate(free): K[c][j]=sc(r2[k][f],-1)
    for x in [y for r in matmul(S['C1'],K)+matmul(S['C2'],K) for y in r]: assert x=={}
    MK=matmul(S['M'],K); P=[MK[f] for f in free]
    return K,free,left,P,MK
def twelve():
    S=sector(1); ix={k:i for i,k in enumerate(S['names'])}
    return (S,)+physical(S,[ix[0,1,2,3],ix[6,0,2,4]],[ix[6,0,1],ix[6,2,3],ix[7,4,5]])
def verdict(L):
    r=[zero(x) for x in L]; return {v:r.count(v) for v in set(r)}
if __name__=='__main__':
    import time; t=time.time()
    print('solved fluxes satisfy the Einstein equations:',all(not onshell(add(a,b,-1)) for a,b in zip(o.ricci(),o.stress())))
    S,K,free,left,P,MK=twelve(); print('12-sector: raw',S['n'],'free',len(free),'left-over constraints vanish:',all(x=={} for x in left),'largest entry of P has',max(len(x) for r in P for x in r),'terms')
    KP=matmul(K,P); print('operator keeps the constraints (M K = K P):',verdict([add(a,b,-1) for r,s in zip(MK,KP) for a,b in zip(r,s)]),'%.0fs'%(time.time()-t))
    print('unused mu-nu trace equation:',verdict([x for r in matmul(S['E0'],K) for x in r]),'%.0fs'%(time.time()-t))
    N=norm(S); KT=[list(r) for r in zip(*K)]; NK=matmul(KT,matmul(N,K)); NP=matmul(NK,P)
    print('self-adjoint (N P symmetric):',verdict([add(NP[i][j],NP[j][i],-1) for i in range(12) for j in range(i)]),'%.0fs'%(time.time()-t))
