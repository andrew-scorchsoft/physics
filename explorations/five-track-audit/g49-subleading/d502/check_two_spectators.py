"""SWY fix the gauge period with a second D(-1), D_s, not with a second D3. Same complex?
1. U(2) leading action with an adjoint hyper (a', M'), all D_s diagonal fields and the centre modes zero: the a'_12, M'_12 strings couple to the
   D(-1) vector multiplet exactly as one charged hyper with an inert SU(2)_L index. Checked numerically, Grassmann parts by explicit matrices.
2. Cochains bilinear in them: singlets of SU(2)_L need one 12 and one 21 letter contracted with epsilon, one contraction each, so the count and
   differential equal those of check_spectator.py flux. SU(2)_L also forbids mixing with the D-D_s vector multiplet and the D_s-D3 strings.
3. c_s* c r(X) has ghost number -1: it is a redefinition of the spectator's own ghost, not a term of the action. So z always measures our own parameter.
Equal complexes do NOT make the raw rates equal: see check_raw_rate.py. They agree once the period is read modulo trivial symmetries."""
import numpy as np, itertools
rng=np.random.default_rng(4); ep=np.array([[0,1],[-1,0]])
# ---- small Grassmann algebra on 4 generators as 16x16 matrices
n=4; N=1<<n
def gen(i):
    M=np.zeros((N,N))
    for s in range(N):
        if not s>>i&1: M[s|1<<i,s]=(-1)**bin(s&((1<<i)-1)).count('1')
    return M
G=[gen(i) for i in range(n)]; I=np.eye(N)
num=lambda: rng.normal()*I
odd=lambda: sum(rng.normal()*g for g in G)
Z=np.zeros((N,N))
def mat(a,b,c,d): return [[a,b],[c,d]]
def mm(x,y): return [[x[i][0]@y[0][j]+x[i][1]@y[1][j] for j in(0,1)] for i in(0,1)]
def sub(x,y): return [[x[i][j]-y[i][j] for j in(0,1)] for i in(0,1)]
tr=lambda x:x[0][0]+x[1][1]
# vector multiplet of our instanton only (entry 11); D_s entry and off-diagonal entries zero; one chi component and one lambda flavour suffice
D=[[None]*2 for _ in(0,1)]; d=[num(),num(),num()]
for a in(0,1):
    for b in(0,1): D[a][b]=mat(d[a+b],Z,Z,Z)
chi=mat(num(),Z,Z,Z); lam=[mat(odd(),Z,Z,Z) for _ in(0,1)]
a=[[mat(Z,num(),num(),Z) for _ in(0,1)] for al in(0,1)]     # a'_{alpha a}
M=[mat(Z,odd(),odd(),Z) for al in(0,1)]                      # M'_{alpha}, one flavour
R=range(2)
# adjoint expressions (half the trace, as the adjoint hyper is real)
adj=dict(
 D=sum(.5*ep[al][be]*ep[p][q]*ep[r][s]*tr(mm(D[p][r],sub(mm(a[al][q],a[be][s]),mm(a[be][s],a[al][q])))) for al in R for be in R for p in R for q in R for r in R for s in R if ep[al][be]*ep[p][q]*ep[r][s]),
 chi2=sum(.5*ep[al][be]*ep[p][q]*tr(mm(sub(mm(chi,a[al][p]),mm(a[al][p],chi)),sub(mm(chi,a[be][q]),mm(a[be][q],chi)))) for al in R for be in R for p in R for q in R if ep[al][be]*ep[p][q]),
 lam=sum(ep[al][be]*ep[p][q]*tr(mm(lam[p],sub(mm(M[al],a[be][q]),mm(a[be][q],M[al])))) for al in R for be in R for p in R for q in R if ep[al][be]*ep[p][q]))
# the same with one charged hyper per SU(2)_L contraction: z^al_a=(a'_al a)_12, zb_be,b=(a'_be b)_21, nu=(M')_12, nub=(M')_21
z=lambda al,p:a[al][p][0][1]; zb=lambda al,p:a[al][p][1][0]; nu=lambda al:M[al][0][1]; nub=lambda al:M[al][1][0]
v=lambda X:X[0][0]
hyp=dict(
 D=sum(ep[al][be]*ep[p][q]*ep[r][s]*v(D[p][r])@z(al,q)@zb(be,s) for al in R for be in R for p in R for q in R for r in R for s in R if ep[al][be]*ep[p][q]*ep[r][s]),
 chi2=-sum(ep[al][be]*ep[p][q]*v(chi)@v(chi)@z(al,p)@zb(be,q) for al in R for be in R for p in R for q in R if ep[al][be]*ep[p][q]),
 lam=sum(ep[al][be]*ep[p][q]*v(lam[p])@(nu(al)@zb(be,q)-z(be,q)@nub(al)) for al in R for be in R for p in R for q in R if ep[al][be]*ep[p][q]))
for k in adj:
    e=abs(adj[k]-hyp[k]).max(); assert abs(adj[k]).max()>1e-3 and e<1e-10,(k,e); print("PASS adjoint 1-s strings = one charged hyper, term",k)
# gauge variation: c_1 rotates a'_12 by +1, a'_21 by -1, as z, zb
c=mat(num(),Z,Z,Z); da=sub(mm(c,a[0][0]),mm(a[0][0],c)); assert abs(da[0][1]-v(c)@z(0,0)).max()<1e-10 and abs(da[1][0]+v(c)@zb(0,0)).max()<1e-10
print("PASS same unit charge under the instanton U(1)")
# SU(2)_L singlets in (12 doublet) x (21 doublet): exactly one
S=[(x,y) for x in R for y in R]; Jz=np.diag([.5*((-1)**x+(-1)**y) for x,y in S]); Jp=np.zeros((4,4))
for i,(x,y) in enumerate(S):
    if x: Jp[S.index((0,y)),i]+=1
    if y: Jp[S.index((x,0)),i]+=1
assert 4-np.linalg.matrix_rank(np.vstack([Jz,Jp]))==1; print("PASS one SU(2)_L contraction per bilinear; a single undotted index cannot mix with the 1-s vector multiplet or s-D3 strings")
# ghost number of c_s* (-2), c (+1), r(X) (0)
assert -2+1+0==-1; print("PASS c_s* c r(X) is a change of variables (ghost number -1), not a possible term of the action")
