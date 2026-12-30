"""Exact (rational arithmetic) (1,1)-form Laplacian in the 8 at the Kaehler-Einstein point alpha^2=(1/2,1/2,1)."""
import sympy as sp, itertools
f={}
def setf(a,b,c,v):
    for p,s in [((a,b,c),1),((b,c,a),1),((c,a,b),1),((b,a,c),-1),((a,c,b),-1),((c,b,a),-1)]: f[tuple(x-1 for x in p)]=s*v
for a,b,c,v in [(1,5,4,1),(1,3,6,1),(2,4,6,1),(2,3,5,1),(3,4,7,1),(5,7,6,1),(1,2,7,2),(3,4,8,sp.sqrt(3)),(5,6,8,sp.sqrt(3))]: setf(a,b,c,v)
n8=[1]*7+[sp.sqrt(3)]                         # T8' = sqrt3 T8  makes everything rational
F=lambda k,i,j: sp.nsimplify(f.get((k,i,j),0)*n8[i]*n8[j]/n8[k])
rho=[sp.Matrix(8,8,lambda K,J:F(K,I,J)) for I in range(8)]
gV=[1]*7+[3]; a2=[sp.Rational(1,2)]*4+[1,1]
B={p:list(itertools.combinations(range(6),p)) for p in range(5)}
def wedge(i,b):
    if i in b: return None,0
    c=sorted((i,)+b); return tuple(c),(-1)**c.index(i)
def dmat(p):   # on coefficient vectors (form index, V index)
    N,M=len(B[p]),len(B[p+1]); D=sp.zeros(M*8,N*8)
    for n,b in enumerate(B[p]):
        for i in range(6):
            c,s=wedge(i,b)
            if s:
                m=B[p+1].index(c)
                D[m*8:m*8+8,n*8:n*8+8]+=s*rho[i]
        for pos,k in enumerate(b):          # d lam^k=-1/2 f^k_ij lam^i lam^j (horizontal)
            rest=b[:pos]+b[pos+1:]
            for i,j in B[2]:
                v=-F(k,i,j)
                if v==0: continue
                c1,s1=wedge(j,rest); 
                if not s1: continue
                c2,s2=wedge(i,c1)
                if not s2: continue
                m=B[p+1].index(c2)
                for a in range(8): D[m*8+a,n*8+a]+=(-1)**pos*s1*s2*v
    return D
def equiv(p):
    N=len(B[p]); rows=[]
    for al in (6,7):
        A=sp.zeros(N*8,N*8)
        for n,b in enumerate(B[p]):
            A[n*8:n*8+8,n*8:n*8+8]+=rho[al]
            for pos,k in enumerate(b):       # L_al lam^k = -f^k_{al j} lam^j
                for j in range(6):
                    v=-F(k,al,j)
                    if v==0: continue
                    rest=b[:pos]+b[pos+1:]; c,s=wedge(j,rest)
                    if not s: continue
                    m=B[p].index(c)
                    for a in range(8): A[m*8+a,n*8+a]+=(-1)**pos*s*v
        rows.append(A)
    return sp.Matrix.hstack(*sp.Matrix.vstack(*rows).nullspace())
def gram(p):
    d=[]
    for b in B[p]:
        w=sp.Integer(1)
        for i in b: w/=a2[i]
        d+=[w*g for g in gV]
    return sp.diag(*d)
E={p:equiv(p) for p in (1,2,3)}; print('multiplicities of 8 in 1,2,3-forms:',[E[p].cols for p in (1,2,3)])
G={p:E[p].T*gram(p)*E[p] for p in E}
def red(p): 
    Y=dmat(p)*E[p]; return (E[p+1].T*gram(p+1)*E[p+1]).inv()*E[p+1].T*gram(p+1)*Y, Y
d1,Y1=red(1); d2,Y2=red(2); assert sp.simplify(E[2]*d1-Y1)==sp.zeros(*Y1.shape) and E[3]*d2-Y2==sp.zeros(*Y2.shape) and d2*d1==sp.zeros(d2.rows,d1.cols)
ds2=G[1].inv()*d1.T*G[2]; ds3=G[2].inv()*d2.T*G[3]
Lap=d1*ds2+ds3*d2
# J=a1^2 j1+a2^2 j2-a3^2 j3, j1=l12, j2=-l34, j3=l56. J^m_n on l^i: derivation
Jc={(0,1):1,(2,3):-1,(4,5):-1}        # orthonormal components, frame pairs have equal alpha so same in lam-basis
Jm=sp.zeros(6,6)
for (i,j),s in Jc.items(): Jm[i,j]=s; Jm[j,i]=-s
N=len(B[2]); JD=sp.zeros(N*8,N*8); tr=sp.zeros(8,N*8)
for n,b in enumerate(B[2]):
    for a in range(8): tr[a,n*8+a]=Jm[b[0],b[1]]/a2[b[0]] if Jm[b[0],b[1]]!=0 else 0
    for pos,k in enumerate(b):
        for j in range(6):
            v=Jm[j,k]
            if v==0: continue
            rest=b[:pos]+b[pos+1:]; c,s=wedge(j,rest)
            if not s: continue
            m=B[2].index(c)
            for a in range(8): JD[m*8+a,n*8+a]+=(-1)**pos*s*v
P=sp.Matrix.vstack(JD*E[2],tr*E[2],ds2).nullspace(); P=sp.Matrix.hstack(*P); print('dim of primitive transverse (1,1) in the 8:',P.cols)
X=Lap*P; R=(P.T*P).inv()*P.T*X; assert P*R-X==sp.zeros(*X.shape)
x=sp.Symbol('x'); cp=sp.factor((R/4).charpoly(x).as_expr()); print('EXACT charpoly of Delta/c^2 (c^2=4):',cp,' roots',sp.roots(sp.Poly(cp,x)))
lam=9-sp.sqrt(33); m=sp.simplify(2*(lam+2-sp.sqrt(16*lam+4))); print('m^2L^2=2(lambda+2-sqrt(16 lambda+4)) =',sp.sqrtdenest(m),sp.N(m,20),' equals 30-6sqrt33:',sp.simplify(sp.sqrtdenest(m)-30+6*sp.sqrt(33))==0)
