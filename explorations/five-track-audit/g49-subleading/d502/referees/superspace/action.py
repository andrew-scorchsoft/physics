"""Weight-four action, fitted by exact invariance; off-shell algebra check; equations of motion as needed."""
from calib import *
K4=-pow(4,P-2,P)%P; K5=-pow(2,P-2,P)%P
def terms(M,f):
    """list of gauge-invariant singlets (1x1 Grassmann arrays)"""
    G=M.G; k=M.k; m=G.mul; T={}
    def acc(n,x,c=1): T[n]=G.red(T.get(n,0)+c*x)
    def tr(x): return np.einsum('nii->n',x)[:,None,None]
    R=lambda x: rep(x,k,M.adj)
    chi=lambda A,C:M.chi(f,A,C)
    for (A,C,E,Q),s in E4:
        if A<C and E<Q:
            X=m(R(chi(A,C)),R(chi(E,Q)))
            for a in(0,1): acc('wxxw',m(m(f['wb',a],X),f['w',1-a]),4*s*ep[a][1-a])
            acc('mxm',m(m(f['mub',A],R(chi(E,Q))),f['mu',C]),2*s); acc('mxm',m(m(f['mub',C],R(chi(E,Q))),f['mu',A]),-2*s)
    for a in(0,1):
        for c in(0,1):
            b=1-a;d=1-c; e_=ep[a][b]*ep[c][d]
            acc('wDw',m(m(f['wb',a],R(M.D(f,b,d))),f['w',c]),e_)
            acc('DD',tr(m(M.D(f,a,c),M.D(f,b,d))),e_)
        for A in range(4):
            b=1-a
            acc('wlm',m(m(f['wb',b],R(f['la',a,A])),f['mu',A]),ep[a][b])
            acc('mlw',m(m(f['mub',A],R(f['la',a,A])),f['w',b]),ep[a][b])
            for C in range(4):
                if A!=C:
                    X=chi(A,C);L=f['la',b,C]
                    acc('lxl',tr(m(f['la',a,A],G.red(m(X,L)-m(L,X)))),ep[a][b])
    # [chi,chi]^2 : e_{ABEF} e_{CDGH} tr [chi^{AB},chi^{CD}][chi^{EF},chi^{GH}]
    if k>1:
        prs=[(A,C) for A in range(4) for C in range(A+1,4)]
        dual={}
        for (A,C,E,Q),s in E4:
            if A<C and E<Q: dual[A,C]=((E,Q),s)
        for p in prs:
            for q in prs:
                p2,s1=dual[p];q2,s2=dual[q]
                c1=m(f[('X',)+p],f[('X',)+q])-m(f[('X',)+q],f[('X',)+p]); c2=m(f[('X',)+p2],f[('X',)+q2])-m(f[('X',)+q2],f[('X',)+p2])
                acc('xx2',tr(m(G.red(c1),G.red(c2))),16*s1*s2)
    return T
def rk(M):
    import flint
    F=flint.nmod_mat(len(M),len(M[0]),[int(x)%P for r in M for x in r],P); N,n=F.nullspace(); return [[int(N[i,j]) for i in range(len(M[0]))] for j in range(n)]
def fit(names,k=2,rows=12):
    out=[]
    import calib
    for s in range(rows):
        calib.rng=np.random.default_rng(100+s)
        G=Alg(3);M=Model(k,G,True,K4,K5); f=rnd(M,1,2)   # one theta, two etas
        # also odd-in-eta variation needs single eta: linear fermion part captured with eta components
        g=params(G,0); d=M.s(f,g); a=terms(M,f); b=terms(M,add(f,d))
        v=[G.red(b[n]-a[n]) for n in names]
        for i in range(8):
            if any(x[i,0,0] for x in v): out.append([x[i,0,0] for x in v])
    return rk(out) if out else None
def sm(x):
    for q in range(1,70):
        p=x*q%P; p=p-P if p>P//2 else p
        if abs(p)<200: return f"{p}/{q}"
    return x
if __name__=="__main__":
    for names in (['wxxw','mxm','wDw','wlm','mlw'],['DD','lxl','xx2']):
        r=fit(names); 
        for v in r:
            i=next(j for j,x in enumerate(v) if x); print(names,[sm(x*pow(v[i],P-2,P)%P) for x in v])
