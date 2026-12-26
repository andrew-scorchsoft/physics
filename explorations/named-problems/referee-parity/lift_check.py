"""Does Q8 (right-moving, in SU(2)_R) lift to momentum/winding states of the Gamma^{4,4}(D4) torus,
without extension, and commute with the lifted orbifold twist g?
Lifts are U_h|p> = u_h(p)|hp>, with u_h(p)u_h(q)/u_h(p+q) = eps(hp,hq)/eps(p,q); freedom = characters of Gamma in U(1).
A linear system A x = b over R/Z is soluble iff every integer y with yA=0 has y.b integer."""
import itertools, sympy as sp
from fractions import Fraction as F
from sympy.matrices.normalforms import smith_normal_form
def qm(a,b):
    return (a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3], a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
            a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1], a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0])
D4=[(1,-1,0,0),(0,1,-1,0),(0,0,1,-1),(0,0,1,1)]
h=sp.Rational(1,2)
W=[(1,0,0,0),(h,h,h,h),(0,1,0,0),(0,0,1,0)]
# D4* basis; Gamma = {(a,b): a in D4*, a-b in D4}: basis (w,w) and (r,0)
Ws=sp.Matrix([(1,0,0,0),(0,1,0,0),(0,0,1,0),(h,h,h,h)])
B=sp.Matrix([list(Ws.row(i))+list(Ws.row(i)) for i in range(4)]+[list(r)+[0]*4 for r in D4])
eta=sp.diag(1,1,1,1,-1,-1,-1,-1)
G=B*eta*B.T; assert abs(G.det())==1 and all(G[i,i]%2==0 for i in range(8))
Bi=B.inv()
def rmat(f): return sp.Matrix([f(tuple(1 if a==b else 0 for a in range(4))) for b in range(4)])
def emb(L,R):
    M=B*sp.diag(L,R)*Bi; assert all(x.is_integer for x in M), "not an automorphism"; assert M*G*M.T==G
    return M
I4=sp.eye(4)
Ri=rmat(lambda e:qm(e,(0,1,0,0))); Rj=rmat(lambda e:qm(e,(0,0,1,0)))
gR=rmat(lambda e:qm((0,1,0,0),e))
def refl(r):
    r=sp.Matrix([r]); return I4-2*r.T*r/(r*r.T)[0]
cox=refl(D4[0])*refl(D4[1])*refl(D4[2])*refl(D4[3])
mods={"nV=2 L=(1/6,1/2)":cox,"nV=4 L=(0,1/3)":refl(D4[0])*refl(D4[1]),"nV=8 L=(1/2,0)":sp.diag(-1,-1,1,1),
      "gL=1 (het 22-type, R order 4)":I4,"gL=1,R=-1":I4,"nV=14II L=-1? (trivial test)":-I4}
C=sp.zeros(8)     # bilinear cocycle, upper triangular
for i in range(8):
    for j in range(8): C[i,j]= G[i,i]/2 if i==j else (G[i,j] if i<j else 0)
def Bf(p,q): return (p*C*q.T)[0]
# action on row coordinates p -> p*M. quadratic exponent stored as function on lattice (values in 1/2 Z / Z -> store mod 2)
def quad(M):
    P=M*C*M.T-C               # u(p)u(q)/u(p+q) = (-1)^{pPq}; symmetric mod 2
    assert all((P[i,j]-P[j,i])%2==0 for i in range(8) for j in range(8))
    # u(p)=(-1)^{f(p)}, f(sum n_i e_i)= sum_{i<j} n_i n_j P_ij + sum n_i(n_i-1)/2 P_ii, f(e_i)=0
    def f(p): return (sum(p[i]*p[j]*P[i,j] for i in range(8) for j in range(i+1,8))+sum(p[i]*(p[i]-1)/2*P[i,i] for i in range(8)))%2
    return f
E8=[sp.Matrix([[1 if a==b else 0 for a in range(8)]]) for b in range(8)]
def solve(gens,words):
    names=list(gens); f={n:quad(gens[n]) for n in names}; inv={n:gens[n].inv() for n in names}
    A=[];b=[]
    for w in words:
        for e in E8:
            row=[0]*(8*len(names)); s=0; p=e
            for n,sg in w:
                k=names.index(n)
                if sg==1:
                    s+=f[n](p); 
                    for t in range(8): row[8*k+t]+=p[t]
                    p=p*gens[n]
                else:
                    p=p*inv[n]; s-=f[n](p)
                    for t in range(8): row[8*k+t]-=p[t]
            assert p==e,"word is not a relation"
            A.append(row); b.append(sp.Rational(s%2,2))
    A=sp.Matrix(A);b=sp.Matrix(b)
    # x mod 1 solves A x = -b. left integer kernel test through row-reduction with unimodular transforms
    m=A.rows; T=sp.eye(m); H=A.copy(); r=0
    H=H.tolist();T=T.tolist()
    for c in range(A.cols):
        while True:
            nz=[i for i in range(r,m) if H[i][c]!=0]
            if not nz: break
            i0=min(nz,key=lambda i:abs(H[i][c])); H[r],H[i0]=H[i0],H[r]; T[r],T[i0]=T[i0],T[r]
            done=True
            for i in range(r+1,m):
                q=H[i][c]//H[r][c]
                if q: H[i]=[x-q*y for x,y in zip(H[i],H[r])]; T[i]=[x-q*y for x,y in zip(T[i],T[r])]
                if H[i][c]!=0: done=False
            if done: r+=1;break
    bad=0
    for i in range(r,m):
        assert not any(H[i])
        v=sum(x*y for x,y in zip(T[i],b))
        if v.q!=1: bad+=1
    return bad==0,m-r
i,j,g=("i",1),("j",1),("g",1); ii,ji,gi=("i",-1),("j",-1),("g",-1)
Q=[[i,i,ji,ji],[i,j,i,ji],[i,i,i,i]]
gens={"i":emb(I4,Ri),"j":emb(I4,Rj)}
ok=[w for w in Q]
for w in ok:
    M=sp.eye(8)
    for n,s in w: M=M*(gens[n] if s==1 else gens[n].inv())
    assert M==sp.eye(8)
print("Q8 lifts unextended on Gamma44(D4):",solve(gens,Q))
for name,L in mods.items():
    R=-I4 if "R=-1" in name else gR
    gg=dict(gens); gg["g"]=emb(L,R)
    print(name,"charpoly L",sp.factor(L.charpoly().as_expr()),"fix dim",4-(L-I4).rank(),"-> Q8 lift commuting with g:",solve(gg,Q+[[i,g,ii,gi],[j,g,ji,gi]]))
