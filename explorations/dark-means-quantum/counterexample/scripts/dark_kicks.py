"""The extra dark kicks in few-mode models: darkness, no average force, entangling, heat.
Modes: species 1 has f1 and g1; species 2 has f2 and h2. Each mode is cut at d levels.
Law J : V = P(f1 occupied) P(f2 occupied)            (needs one particle of each species)
Law H : V = P(f2 occupied) P(h2 occupied) W_±(g1)    (two particles of species 2, then a random push on 1)
"""
import numpy as np, itertools
from scipy.linalg import expm
rng=np.random.default_rng(2)
d=3; names=['f1','g1','f2','h2']; dims=[d,6,d,d]
def op(k,X):
    M=np.eye(1)
    for j,D in enumerate(dims): M=np.kron(M,X if j==k else np.eye(D))
    return M
low=lambda D:np.diag(np.sqrt(np.arange(1,D)),1)
occ=lambda D:np.diag([0.]+[1.]*(D-1))
dag=lambda X:X.conj().T
D=np.prod(dims)
QJ=op(0,occ(d))@op(2,occ(d))
b2=op(2,occ(d))@op(3,occ(d))
a=[low(x) for x in dims]
s=0.5; Wp=op(1,expm(1j*s*(a[1]+dag(a[1])))); Wm=dag(Wp)
def L(Vs,r):
    o=0
    for V in Vs:
        K=dag(V)@V; o=o+V@r@dag(V)-.5*(K@r+r@K)
    return o
laws={'J':[QJ],'H':[b2@Wp/np.sqrt(2),b2@Wm/np.sqrt(2)]}
def ket(*n):
    v=np.eye(1)
    for j,k in enumerate(n): e=np.zeros((dims[j],1)); e[k]=1; v=np.kron(v,e)
    return v
def pure(v): v=v/np.linalg.norm(v); return v@dag(v)
vac=ket(0,0,0,0); p1=ket(1,0,0,0)+.7*ket(0,1,0,0); p2=ket(0,0,1,0)-.4j*ket(0,0,0,1)
for n,V in laws.items():
    print(f"Law {n}")
    print("  dark: vacuum %.0e, any one particle of 1 %.0e, of 2 %.0e, superposed with vacuum %.0e"%tuple(np.abs(L(V,pure(v))).max() for v in (vac,p1,p2,vac+p1+p2)))
    print("  one of each: change %.2f; two of species 2: change %.2f"%(np.abs(L(V,pure(ket(1,0,1,0)+ket(0,1,1,0)))).max(),np.abs(L(V,pure(ket(0,0,1,1)))).max()))
    N1=op(0,dag(a[0])@a[0])+op(1,dag(a[1])@a[1]); N2=op(2,dag(a[2])@a[2])+op(3,dag(a[3])@a[3])
    x1=op(1,a[1]+dag(a[1]))
    r=pure(ket(0,0,1,1)); r2=pure(ket(0,0,1,1)+.5*ket(0,1,1,1)+.3*ket(0,2,1,1))
    print("  with two of species 2 there: d<N1>=%.3f (s^2=%.3f), d<N2>=%.1e, average push on 1 %.1e"%(np.trace(L(V,r)@N1).real,s*s,np.trace(L(V,r)@N2).real,np.trace(L(V,r2)@x1).real))
print("Entangling at first order: least eigenvalue of the partly transposed change, on the input's null space")
def ent(V,v1,v2,d1,d2):
    v=np.kron(v1,v2); v=v/np.linalg.norm(v); r=np.outer(v,v.conj()); dr=L(V,r)
    PT=lambda M:M.reshape(d1,d2,d1,d2).transpose(0,3,2,1).reshape(d1*d2,d1*d2)
    w=np.kron(v1,v2.conj()); w/=np.linalg.norm(w); P=np.eye(d1*d2)-np.outer(w,w.conj())
    return np.linalg.eigvalsh(P@PT(dr)@P)[0]
d1=dims[0]*dims[1]; d2=dims[2]*dims[3]
rv=lambda n:rng.normal(size=n)+1j*rng.normal(size=n)
for n,V in laws.items():
    print(f"  law {n}: worst over 60 random product inputs {min(ent(V,rv(d1),rv(d2),d1,d2) for _ in range(60)):.4f}")
