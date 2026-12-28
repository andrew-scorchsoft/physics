"""Referee 1. Exact co-closed primitive (1,1)-forms in the 8 on the Kaehler-Einstein flag space, by exterior calculus only (no covariant derivatives). About 20 s."""
import importlib.util, os, itertools, sympy as sp, numpy as np
_s=importlib.util.spec_from_file_location('flag8',os.path.join(os.path.dirname(os.path.abspath(__file__)),'referee-1-flag8.py')); _m=importlib.util.module_from_spec(_s); _s.loader.exec_module(_m)
f,dx,B2=_m.f,_m.dx,_m.B2
A=[sp.Rational(1,2)]*4+[sp.Integer(1)]*2
def dform(T):  # T[I,a..] k-form coefficients; dT via dx^I and d lambda^c=-1/2 f^c_ab l^a l^b, (dw)_{a b..}= cyclic
    k=T.ndim-1; O=np.zeros((8,)+(6,)*(k+1),dtype=object); 
    X=np.einsum('aIK,I...->Ka...',dx[:6].astype(object),T)
    # antisymmetrise: (dw)_{a0..ak}=sum_i (-1)^i e_{ai} w_{..} + sum_{i<j} (-1)^{i+j} w([e_i,e_j],...)
    for idx in itertools.combinations(range(6),k+1):
        v=np.zeros(8,dtype=object)
        for i in range(k+1):
            r=idx[:i]+idx[i+1:]; v=v+(-1)**i*X[(slice(None),idx[i])+r]
        for i in range(k+1):
            for j in range(i+1,k+1):
                r=tuple(idx[m] for m in range(k+1) if m not in(i,j))
                for c in range(6):
                    if f[c,idx[i],idx[j]]: v=v+(-1)**(i+j)*int(f[c,idx[i],idx[j]])*T[(slice(None),c)+r]
        for p in itertools.permutations(range(k+1)):
            O[(slice(None),)+tuple(idx[m] for m in p)]=v*round(np.linalg.det(np.eye(k+1)[list(p)]))
    return O
def star(T):
    k=T.ndim-1; O=np.zeros((8,)+(6,)*(6-k),dtype=object); vol=sp.sqrt(sp.prod(A))
    for idx in itertools.combinations(range(6),k):
        r=tuple(m for m in range(6) if m not in idx); s=round(np.linalg.det(np.eye(6)[list(idx+r)])); v=T[(slice(None),)+idx]*vol*s/sp.prod([A[m] for m in idx])
        for p in itertools.permutations(range(6-k)): O[(slice(None),)+tuple(r[m] for m in p)]=v*round(np.linalg.det(np.eye(6-k)[list(p)]))
    return O
def coef(T,basis):
    M=sp.Matrix([list(b.reshape(-1)) for b in basis]).T; v=sp.Matrix(list(T.reshape(-1))); nz=[i for i in range(M.rows) if any(M[i,j]!=0 for j in range(M.cols)) or v[i]!=0]
    M=M.extract(nz,range(M.cols)); v=v.extract(nz,[0]); s=(M.T*M).inv()*M.T*v; assert sp.simplify(M*s-v)==sp.zeros(len(nz),1); return s
J=np.zeros((6,6),dtype=object)
for (a,b,s,al) in [(0,1,1,A[0]),(2,3,-1,A[2]),(4,5,-1,A[4])]: J[a,b]=s*al; J[b,a]=-s*al
if __name__=='__main__':
    for P in (1,-1):
        bs=[b.astype(object) for b in B2[P]]; n=len(bs)
        Lap=sp.zeros(n,n); cod=[]; pr=[]; typ=[]
        Ji=np.array([[J[a,b]/A[b] for b in range(6)] for a in range(6)],dtype=object)   # J_a^b
        for k,b in enumerate(bs):
            dl=lambda T:star(dform(star(T)))*(-1)     # codifferential in even dimension: -*d*
            db=dl(b); cod.append(db.reshape(-1)); L=dl(dform(b)) + (dform(db)); Lap[:,k]=coef(L,bs)
            pr.append(np.einsum('ab,Kab,a,b->K',J,b,1/np.array(A),1/np.array(A)))
            typ.append((np.einsum('ac,bd,Kcd->Kab',Ji,Ji,b)-b).reshape(-1))
        C=sp.Matrix([list(map(sp.nsimplify,r)) for r in np.array(cod).T if any(x!=0 for x in r)]+[list(r) for r in np.array(pr).T if any(x!=0 for x in r)]+[list(r) for r in np.array(typ).T if any(x!=0 for x in r)])
        K=C.nullspace(); print('parity',P,'2-forms',n,'co-closed primitive (1,1):',len(K))
        if K:
            K=sp.Matrix.hstack(*K); m=(K.T*K).inv()*K.T*Lap*K; assert sp.simplify(Lap*K-K*m)==sp.zeros(n,K.cols); m=m/4  # c^2=4
            print('Laplacian/c^2 on it',m.tolist(),'charpoly',sp.factor(m.charpoly().as_expr()))
            for i,b in enumerate(bs):
                if any(K[i,j]!=0 for j in range(K.cols)): print('  basis',i,[(int(b[I,a,c]),'x%d l%d%d'%(I+1,a+1,c+1)) for I in range(8) for a in range(6) for c in range(a+1,6) if b[I,a,c]],'  coefficients',list(K[i,:]))
