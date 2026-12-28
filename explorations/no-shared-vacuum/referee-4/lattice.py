"""Lattice claims of section 6, recomputed independently of referee-2/check_lattice.py.
(1) Z^(2,1): B preserves form and lattice, link orbit is infinite. (2) Z^(1,1): finite homogeneous state, exact infinite-volume SJ value
from the symbol. (3) Extra control: the 2D lattice with form t^2-2x^2, which HAS an integer boost [[3,4],[2,3]].
(4) parity rule on Z^3: W=1 on even points is allowed once odd points get |Delta|^2/4."""
import numpy as np, itertools
def futures(q,d,T,xm):
    V=[v for v in itertools.product(range(1,T+1),*[range(-xm,xm+1)]*(d-1)) if q(v)>=0]; S=set(V)
    return [v for v in V if not any(tuple(a-b for a,b in zip(v,u)) in S for u in V if u[0]<v[0])]
def least(L,n,d):
    P=np.array(list(itertools.product(range(n),repeat=d))); I={tuple(p):i for i,p in enumerate(P)}; M=np.zeros((len(P),)*2)
    for i,p in enumerate(P):
        for l in L:
            j=I.get(tuple(p+np.array(l)))
            if j is not None: M[i,j]=1; M[j,i]=-1
    return M,P
eta=np.diag([1,-1,-1]); B=np.array([[3,2,2],[2,1,2],[2,2,1]])
print("Z^(2,1): B'eta B=eta",(B.T@eta@B==eta).all(),"det",round(np.linalg.det(B)),"eigenvalues",np.sort(np.linalg.eigvals(B).real).round(4))
q3=lambda v:v[0]**2-v[1]**2-v[2]**2; L3=futures(q3,3,12,12); print("  future links t<=12:",len(L3)," norms",sorted({q3(v) for v in L3}))
print("  image of links with t<=3 under B are links:",all(tuple(B@np.array(v)) in set(futures(q3,3,17,17)) for v in L3 if v[0]<=2))
qa=lambda v:v[0]**2-v[1]**2; La=futures(qa,2,12,12); print("Z^(1,1): future links",La)
k=(np.arange(2000)+.5)/2000*2*np.pi; k0,k1=np.meshgrid(k,k)
s=2*sum(np.sin(l[0]*k0+l[1]*k1) for l in La); print("  SJ W(x,x) on the whole lattice = half mean|symbol| =",round(np.abs(s).mean()/2,4),"; w=1 state gives",len(La))
qb=lambda v:v[0]**2-2*v[1]**2; Lb=futures(qb,2,60,45); C=np.array([[3,4],[2,3]]); e=np.diag([1,-2]); print("form t^2-2x^2: C'eC=e",(C.T@e@C==e).all()," future links t<=60:",Lb)
for name,L,d,ns in (("Z^(1,1)",La,2,(8,16,32,48)),("t^2-2x^2",Lb,2,(8,16,32,48)),("Z^(2,1)",L3,3,(4,6,8,10,12))):
    print(" ",name,"least mean W(x,x):",[(n,round(np.abs(np.linalg.eigvalsh(1j*least(L,n,d)[0])).sum()/2/n**d,3)) for n in ns])
L1=[v for v in L3 if q3(v)==1]
for n in (4,6,8,10):
    M,P=least(L1,n,3); ev=P.sum(1)%2==0; s2=np.linalg.norm(M,2)**2/4; W=np.diag(np.where(ev,1.,s2+1e-9))+.5j*M
    print(f"  parity rule side {n}: joins equal parity? {bool(np.abs(M[np.ix_(ev,ev)]).any())}; W=1 on even, {s2:.2f} on odd: least eigenvalue {np.linalg.eigvalsh(W)[0]:.1e}")
