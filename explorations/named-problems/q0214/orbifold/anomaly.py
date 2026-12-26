"""Relative anomaly in H^3(G,U(1)) between two phase lifts of the same lattice action.
g'=U(w_g) g ; m(g,h)=w_g+g w_h-w_gh in Gamma ;
alpha(g,h,k)= (1/2) w_g.g m(h,k) + phi_g(m(h,k)) + (1/2)[B(g m(h,k),m(g,hk)) - B(m(g,h),m(gh,k))]  (mod 1)."""
from orb import *
class Group:
    def __init__(s,gens):
        n=gens[0].L.n; I=El(gens[0].L,np.array([[int(i==j) for j in range(n)] for i in range(n)],dtype=object),[0]*n)
        s.words=[()]; s.el=[I]; keys={I.key():0}
        t=0
        while t<len(s.el):
            for a,g in enumerate(gens):
                x=g*s.el[t]
                if x.key() not in keys: keys[x.key()]=len(s.el); s.el.append(x); s.words.append((a,)+s.words[t])
            t+=1
        s.n=len(s.el); s.tab=[[keys[(x*y).key()] for y in s.el] for x in s.el]; s.keys=keys
def cycles(tab):
    """basis of 3-cycles of the normalised bar complex; identity is element 0"""
    N=len(tab); r=range(1,N); c3=list(itertools.product(r,r,r)); i2={c:t for t,c in enumerate(itertools.product(r,r))}
    A=np.zeros((len(i2),len(c3)),dtype=object)
    for t,(g,h,k) in enumerate(c3):
        for sg,c in ((1,(h,k)),(-1,(tab[g][h],k)),(1,(g,tab[h][k])),(-1,(g,h))):
            if 0 not in c: A[i2[c],t]+=sg
    # integral kernel by column reduction
    A=A.copy(); V={t:{t:1} for t in range(len(c3))}; cols=[{i:A[i,t] for i in range(len(i2)) if A[i,t]} for t in range(len(c3))]
    piv=0; act=list(range(len(c3)))
    for row in range(len(i2)):
        while True:
            nz=[t for t in act if cols[t].get(row,0)]
            if len(nz)<=1: break
            p=min(nz,key=lambda t:(abs(cols[t][row]),len(V[t])))
            for t in nz:
                if t==p: continue
                q=cols[t][row]//cols[p][row]
                for D in (cols,V):
                    for k_,v in list(D[p].items()):
                        x=D[t].get(k_,0)-q*v
                        if x: D[t][k_]=x
                        else: D[t].pop(k_,None)
        if nz: act.remove(nz[0])
    return [{c3[k]:v for k,v in V[t].items()} for t in act]
def shiftcov(L,Gi,g0,g1):
    """w (contravariant, rational) with phi'_g(p)=phi_g(p)+w.(g p)"""
    d=[a-b for a,b in zip(g1.a,g0.a)]           # covector on p
    # w^T G M p = d.p -> w = G^-1 M^-T d ; M^-T = G M G^-1  => w = M G^-1 d
    x=[sum(Gi[i][j]*d[j] for j in range(L.n)) for i in range(L.n)]
    return [sum(g0.M[i,j]*x[j] for j in range(L.n)) for i in range(L.n)]
def alpha(L,G0,G1):
    """G0,G1: Group objects with matching words"""
    n=L.n; gi=sp.Matrix(L.G.tolist()).inv(); Gi=[[int(gi[i,j]) for j in range(n)] for i in range(n)]
    N=G0.n; assert G0.tab==G1.tab
    w=[shiftcov(L,Gi,a,b) for a,b in zip(G0.el,G1.el)]
    act=lambda g,v:[sum(G0.el[g].M[i,j]*v[j] for j in range(n)) for i in range(n)]
    m={}
    for g in range(N):
        for h in range(N):
            x=act(g,w[h]); v=[w[g][i]+x[i]-w[G0.tab[g][h]][i] for i in range(n)]
            assert all(F(y).denominator==1 for y in v); m[g,h]=[int(y) for y in v]
    B=lambda u,v:int(np.array(u,dtype=object).dot(L.B).dot(np.array(v,dtype=object)))
    wG=[[sum(w[g][i]*L.G[i,j] for i in range(n)) for j in range(n)] for g in range(N)]
    memo={}
    def al(g,h,k):
        if (g,h,k) not in memo:
            u=act(g,m[h,k])
            memo[g,h,k]=(sum(a*b for a,b in zip(wG[g],u))/2+G0.el[g].phi(m[h,k])
                +F(B(u,m[g,G0.tab[h][k]])-B(m[g,h],m[G0.tab[g][h],k]),2))%1
        return memo[g,h,k]
    return al
def closed(tab,al,trials=None):
    N=len(tab); T=itertools.product(range(N),repeat=4)
    return all((al(h,k,l)-al(tab[g][h],k,l)+al(g,tab[h][k],l)-al(g,h,tab[k][l])+al(g,h,k))%1==0 for g,h,k,l in T)
