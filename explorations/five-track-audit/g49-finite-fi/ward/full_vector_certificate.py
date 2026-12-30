"""Exact coefficient certificate for direct FI Ward identity in newmc conventions.

No approximate solve, integration, or division by Pfaffian required. The JSON
is a single short polynomial certificate, not a numerical test output.
Coordinate and fermion indices are zero based, h1,h2,h3 are x_44...x_46. Verify
  32 M_int R_int = L_int.T d(128 S_h)/dx
  exterior cubic Fierz sum vanishes
  Three trace identities give dS_h/dh1, dS_h/dh2, dS_h/dh3.
Here M=M_int/sqrt(2), R=sqrt(2)*R_int/16, L=L_int/4.
"""
import json
from collections import defaultdict
from pathlib import Path
import numpy as np
from sympy.polys.domains import ZZ_I

G=ZZ_I
z=G(0,0); one=G(1,0); im=G(0,1)
def gg(a):return G(int(a.real),int(a.imag))
def ga(A):return np.array([[gg(q) for q in r] for r in A],dtype=object)
def conj(A):
    return np.vectorize(lambda g: G(g.x,-g.y),otypes=[object])(A)
P=[ga([[0,1],[1,0]]),ga([[0,-1j],[1j,0]]),ga([[1,0],[0,-1]]),ga([[1,0],[0,1]])]
I=P[3]; ep=P[1]*im
kron=np.kron
comm=lambda A,B:A@B-B@A
trace=lambda A:A[0,0]+A[1,1]
dag=lambda A:conj(A.T)
sig=[P[0]*im,P[1]*im,P[2]*im,I]
Ss=[kron(ep,I),kron(P[2],ep),kron(P[0],ep),kron(ep,P[0])*im,kron(I,ep)*im,kron(ep,P[2])*im]
dint=np.array([[[trace(P[u]@comm(P[t],P[v]))//G(2,0) for v in range(4)] for u in range(4)] for t in range(4)],dtype=object)
assert all(trace(P[u]@comm(P[t],P[v]))==2*dint[t,u,v] for t in range(4) for u in range(4) for v in range(4))
id4=kron(I,I)

# M_int is sqrt(2) times matrix in newmc.linear; explicit coefficient construction.
Ms=[]
for m in range(44):
    M=np.full((72,72),z,dtype=object)
    if m<12:
        a,t=divmod(m,3)
        M[:24,24:56]=-kron(kron(sig[a],id4),dint[t,:3,:])
    elif m<36:
        i,t=divmod(m-12,4)
        d=dint[t]
        M[:24,:24]=-kron(kron(ep,Ss[i]),d[:3,:3])
        M[24:56,24:56]=kron(kron(ep,conj(Ss[i])),d)
        M[56:64,64:]=-2*kron(Ss[i],P[t])
    else:
        w=np.full((2,2),z,dtype=object)
        q=m-36
        spin,col=divmod(q%4,2)
        w[spin,col]=one if q<4 else im
        for j in range(4):
            for i in range(2):
                for t in range(4):
                    for c in range(2):
                        r=24+i*16+j*4+t
                        M[r,56+2*j+c]=sum((P[t][c,l]*w[i,l] for l in range(2)),z)
                        M[r,64+2*j+c]=sum(((ep@conj(w))[i,l]*P[t][l,c] for l in range(2)),z)
    M=M-M.T
    Ms.append([(a,b,M[a,b]) for a in range(72) for b in range(72) if M[a,b]])
print('M_int nonzero coefficients:',sum(map(len,Ms)))

# Basis 0 and 1 exact supersymmetry candidates L_int=4L.
fa=lambda s,t: s*3+t if s<8 else 24+(s-8)*4+t
Ls=[]
for basis in [0,1]:
    L=[{} for _ in range(44)]
    aa=[(0,-2j),(0,-2),(4,2j),(4,-2)] if basis==0 else [(4,2j),(4,-2),(0,2j),(0,2)]
    hh=[(10,-1),(9,-1),(11,-1),(11,1j),(9,1j),(10,1j)] if basis==0 else [(14,-1),(13,-1),(15,-1),(15,1j),(13,1j),(14,1j)]
    for m,(s,c) in enumerate(aa):
        for t in range(3):L[3*m+t][fa(s,t)]=gg(c)
    for m,(s,c) in enumerate(hh):
        for t in range(4):L[12+4*m+t][fa(s,t)]=gg(c)
    for t in range(2):
        if basis==0:
            L[36+t][64+t]=G(2,0)
            L[40+t][64+t]=G(0,-2)
            L[38+t][56+t]=G(2,0)
            L[42+t][56+t]=G(0,2)
        else:
            L[36+t][56+t]=G(-2,0)
            L[40+t][56+t]=G(0,-2)
            L[38+t][64+t]=G(2,0)
            L[42+t][64+t]=G(0,-2)
    Ls.append(L)
    # Exterior coefficient of sum_m (L_m psi) psi^T M_m psi:
    fierz=defaultdict(lambda:z)
    for m,entries in enumerate(Ms):
        for a,la in L[m].items():
            for b,c,mc in entries:
                if b>=c or a==b or a==c:continue
                key=tuple(sorted((a,b,c)))
                sign=(-1)**(int(a>b)+int(a>c))
                fierz[key]+=sign*la*mc
    assert not any(fierz.values()),'Fierz identity fails'
    print('Basis',basis,'Fierz coefficients exactly zero:',len(fierz))

# Compute Q-int(x): exact scaled real quadratics from the four pieces in newmc.quad.
# If Hnum=sqrt(2)*H and Anum=sqrt(2)*A, the moment group scales by
# 8sqrt(2), HH by sqrt(2), HA by 2, Hw by sqrt(2). Thus
# G(x)=128 S_h=sum weight*q_int^2 with group weights 1,64,32,64.
def quad_scaled(x):
    a=np.array(x[:12],dtype=object).reshape(4,3)
    h=np.array(x[12:36],dtype=object).reshape(6,4)
    wr=np.array(x[36:40],dtype=object).reshape(2,2)
    wi=np.array(x[40:44],dtype=object).reshape(2,2)
    w=wr+wi*im
    A=np.array([sum((P[t]*a[m,t] for t in range(3)),np.full((2,2),z,object)) for m in range(4)])
    H=np.array([sum((P[t]*h[m,t] for t in range(4)),np.full((2,2),z,object)) for m in range(6)])
    Z=[sum((A[m]*sig[m][0,d] for m in range(4)),np.full((2,2),z,object)) for d in range(2)]
    Wb=[]
    for c in range(3):
        for t in range(4):
            wraw=sum((conj(w)[d,i]*P[c][d,e]*P[t][i,j]*w[e,j] for d in range(2) for e in range(2) for i in range(2) for j in range(2)),z)
            braw=sum((P[c][d,e]*trace(P[t]@comm(dag(Z[d]),Z[e])) for d in range(2) for e in range(2)),z)
            Wb.append(2*wraw-braw)
    groups=[Wb,[q for u in H for v in H for q in comm(u,v).ravel()],[q for u in H for v in A for q in comm(u,v).ravel()],[q for u in H for q in (u@w.T).ravel()]]
    vals=[]; weights=[]
    for weight,group in zip([1,64,32,64],groups):
        for c in group:
            vals.extend([int(c.x),int(c.y)]);weights.extend([weight,weight])
    return np.array(vals,dtype=np.int64),weights

# Polarisation of homogeneous quadratic map, using exactly evaluated integer points
eye=np.full((44,44),z,dtype=object);np.fill_diagonal(eye,one)
qs=np.array([quad_scaled(e)[0] for e in eye])
weights=quad_scaled(eye[0])[1]
qpol=[{} for _ in weights]
for i in range(44):
    for j,val in enumerate(qs[i]):
        if val:qpol[j][(i,i)]=int(val)
    for k in range(i):
        for j,val in enumerate(quad_scaled(eye[i]+eye[k])[0]-qs[i]-qs[k]):
            if val:qpol[j][(k,i)]=int(val)
for i in range(3):qpol[6+8*i][(44+i,)]=-2 # total FI shifts h1,h2,h3
assert qpol[22]=={(36,36):2,(37,37):2,(38,38):-2,(39,39):-2,(40,40):2,(41,41):2,(42,42):-2,(43,43):-2,(46,):-2},qpol[22]

# Polynomial G and derivative dictionaries (integer coefficients).
Gpol=defaultdict(int)
for weight,q in zip(weights,qpol):
    for mon,c in q.items():
        for mon2,c2 in q.items():Gpol[tuple(sorted(mon+mon2))]+=weight*c*c2
Gpol={m:c for m,c in Gpol.items() if c}
dG=[defaultdict(int) for _ in range(47)]
for mon,c in Gpol.items():
    for i in set(mon):
        q=list(mon);q.remove(i)
        dG[i][tuple(q)]+=c*mon.count(i)
print('G polynomial nonzero monomials:',len(Gpol))

# Certificate supplied by a separate reconstruction; no float arithmetic used
NR=[]
for basis,L in enumerate(Ls):
    nr=[defaultdict(lambda:z) for _ in range(72)]
    terms=json.loads(Path(__file__).with_name('ward_vector_coefficients.json').read_text())['terms'][basis]
    for a,i,j,x,y in terms:
        mon=(i,) if j<0 else (i,j)
        nr[a][mon]+=G(x,y)
    NR.append(nr)
    # M_int R_int: 72 rows of cubic or lower polynomials.
    mr=[defaultdict(lambda:z) for _ in range(72)]
    lg=[defaultdict(lambda:z) for _ in range(72)]
    for m,entries in enumerate(Ms):
        for a,b,c in entries:
            for mon,v in nr[b].items():
                mr[a][tuple(sorted((m,)+mon))]+=32*c*v
        for a,c in L[m].items():
            for mon,v in dG[m].items():lg[a][mon]+=c*v
    mr=[{k:v for k,v in poly.items() if v} for poly in mr]
    lg=[{k:v for k,v in poly.items() if v} for poly in lg]
    assert mr==lg,'Ward polynomial identity failed'
    print('Basis',basis,'Ward polynomial identity exactly verified:',sum(map(len,mr)),'nonzero coefficients in 72 rows')
# Trace identities for all three FI derivatives. G=128S and R_int=16R/sqrt(2).
rcross0=NR[0][27]; rcross1=NR[1][43]; rdiag=NR[1][27]
keys=set(rcross0)|set(rcross1)|set(rdiag)|set(dG[44])|set(dG[45])|set(dG[46])
for mon in keys:
    assert 4*(rcross0.get(mon,z)-rcross1.get(mon,z))==G(dG[44].get(mon,0),0)
    assert 4*(rcross0.get(mon,z)+rcross1.get(mon,z))==im*dG[45].get(mon,0)
    assert 8*rdiag.get(mon,z)==G(-dG[46].get(mon,0),0)
print('All three FI trace identities exactly verified')
