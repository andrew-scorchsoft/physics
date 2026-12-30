"""Execute the algebra of the pinned sampler symbolically, and solve Ward
equations independently using only the supplied sparsity pattern for L,R.
Use Python 3, numpy >=2, scipy, sympy. Do not use -O."""
import sys, hashlib, json
from pathlib import Path
from collections import defaultdict,Counter
import sympy as sy
import numpy as np
from sympy import I, sqrt, expand
from sympy.polys.domains import QQ_I
assert __debug__
src=Path(sys.argv[1]) if len(sys.argv)>1 else Path(Path(__file__).resolve().parents[4] / 'papers/gravity/gravity-49/reviews/audit-v4/newmc.py')
coeff=Path(sys.argv[2]) if len(sys.argv)>2 else Path(Path(__file__).resolve().parents[1] / 'ward/ward_vector_coefficients.json')
digest=hashlib.sha256(src.read_bytes()).hexdigest()
assert digest=='d2703ca78c5d32669fe6c4fc4f214390005bdaa446c8485de59a67f60062b11b'
print('pinned newmc.py',digest,'numpy',np.__version__,'sympy',sy.__version__)
# Keep the original sampler's index contractions, replace numeric types only.
# Object-array .real and .view(float) would not extract Re,Im. Verify
# reality first. Use q*conjugate(q) instead of unpacking into two reals.
s=src.read_text().split('eye = np.eye(44)')[0]
s=s[:s.index('assert all(')]+s[s.index('def split('):]
s=s.replace('np.eye(2)','np.eye(2,dtype=object)').replace('np.eye(4)','np.eye(4,dtype=object)').replace('72), complex','72), object')
s=s.replace('np.sqrt(2)','root').replace('2**0.5','root').replace('1j','unit').replace(').real',')').replace(').view(float)',')')
n={'root':sqrt(2),'unit':I}
exec(s,n)
x=sy.symbols('x:47',real=True)
ind={v:i for i,v in enumerate(x)}
xx=np.array(x[:44],object)
M=n['linear'](xx)
assert (M.T==-M).all()
q=n['quad'](xx)
assert all(expand(z-sy.conjugate(z))==0 for z in q[:12])
assert all(not sy.sympify(z).has(sy.Float) for z in list(q)+list(M.flat))
for j in range(3): q[4*j+3]-=x[44+j]/(4*sqrt(2))
# Direct verification of ADHM sign/normalisations in the code.
A,H,w=n['split'](xx)
AA=(A@n['T'][:3].reshape(3,4)).reshape(4,2,2)
Z=np.einsum('mij,md->dij',AA,n['sig'][:,0,:])
X,Y=Z[0],Z[1].conj().T
def bracket(u,v):return u@v-v@u
def norm2(u):return sum(a*sy.conjugate(a) for a in u.flat)
V=[sum((4*q[4*j+k]*n['T'][k] for k in range(4)), np.zeros((2,2),object)) for j in range(3)]
u,v=w
def checkzero(z):assert all(expand(y)==0 for y in z.flat),z
checkzero(V[2]+x[46]*n['I']/2-bracket(X,X.conj().T)-bracket(Y,Y.conj().T)-np.outer(u,u.conj())+np.outer(v,v.conj()))
checkzero((V[0]-I*V[1]+(x[44]-I*x[45])*n['I']/2)/2-bracket(X,Y)-np.outer(u,v.conj()))
v0=[z.subs(dict.fromkeys(x[36:],0)) for z in q[:12]]
assert expand(16*sum(z*z for z in v0)-2*sum(norm2(bracket(u,v)) for u in AA for v in AA))==0
print('direct ADHM real, complex and commutator norm identities hold')
# Extract integer monomials after the exact tensor calculations.
def terms(pol):
    for summand in sy.Add.make_args(expand(pol)):
        c,m=summand.as_independent(*x,as_Add=False)
        a,b=sy.expand(c).as_real_imag()
        assert a.is_Integer and b.is_Integer,(pol,a,b)
        if c:
            yield tuple(sorted(ind[v] for v,k in m.as_powers_dict().items() if v in ind for _ in range(k))), QQ_I(int(a),int(b))
edges=[]
for a,b in zip(*np.nonzero(np.triu(M,1))):
    for (j,),c in terms(sqrt(2)*M[a,b]):edges.append((int(a),int(b),j,c))
print('nonzero upper fermion terms',len(edges))
G=Counter()
for y in q:
    for m,c in terms(128*expand(y)*expand(sy.conjugate(y))):
        assert not c.y
        G[m]+=int(c.x)
dG=[Counter() for j in x]
for m,c in G.items():
    for l,j in enumerate(m):
        if c:dG[j][m[:l]+m[l+1:]]+=c
print('nonzero G coefficients',sum(bool(v) for v in G.values()))
# Solve over Q(i), with only supports known. Gaussian elimination, exact.
zero=QQ_I(0); one=QQ_I(1); ii=QQ_I(0,1)
def solve(equations,nu,first):
    piv={}
    for row,rhs in [({0:one},first)]+[(r,zero) for r in equations]:
        a={k:v for k,v in row.items() if v}
        while a:
            k=max(a)
            c=a.pop(k)
            if k not in piv:
                piv[k]=({j:v/c for j,v in a.items()},rhs/c)
                break
            d,f=piv[k]
            rhs-=c*f
            for j,v in d.items():
                a[j]=a.get(j,zero)-c*v
                if not a[j]:del a[j]
        else:assert not rhs
    assert len(piv)==nu, (len(piv),nu)
    ans=[]
    for j in range(nu):
        d,f=piv[j]
        ans.append(f-sum((v*ans[k] for k,v in d.items()),zero))
    assert all(not sum((v*ans[k] for k,v in row.items()),zero) for row in equations)
    return ans
def accum():
    return defaultdict(lambda:defaultdict(lambda:zero))
solutions=[]
for basis,data in enumerate(json.loads(coeff.read_text())['terms']):
    # Nonzero locations of L in B's proposal, one fermion per x row.
    lcol=[j+k for j in ([0,0,12,12],[12,12,0,0])[basis] for k in range(3)]
    lcol += [j+16*basis+k for j in [32,28,36,36,28,32] for k in range(4)]
    lcol += [j+k for j in ([64,56],[56,64])[basis]*2 for k in range(2)]
    supp=[(a,(i,) if j<0 else (i,j)) for a,i,j,_,_ in data]
    assert len(set(supp))==len(supp)
    rcol=defaultdict(list)
    for k,(a,m) in enumerate(supp,44):rcol[a].append((m,k))
    F=accum(); A=accum()
    for a,b,j,c in edges:
        for u,v,d in [(a,b,c),(b,a,-c)]:
            for m,k in rcol[v]:
                A[u,tuple(sorted(m+(j,)))][k]+=32*d
        l=lcol[j]
        if l!=a and l!=b:F[tuple(sorted((l,a,b)))][j]+= -c if a<l<b else c
    for j,l in enumerate(lcol):
        for m,c in dG[j].items():A[l,m][j]-=QQ_I(c)
    ans=solve(list(F.values())+list(A.values()),44+len(supp),(-2*ii,2*ii)[basis])
    print('basis',basis,'Fierz equations',len(F),'Ward equations including cancellation-only',len(A),'full rank after fixing L[0]',len(ans))
    print('L_int rows',[(lcol[j],str(ans[j])) for j in range(44)])
    assert all(ans[k]==QQ_I(a,b) for k,(*_,a,b) in enumerate(data,44))
    print('all',len(supp),'R_int coefficients recovered')
    solutions.append(dict(zip(supp,ans[44:])))
r,s=solutions
for m in set().union(*dG[44:],{m for a,m in r},{m for a,m in s}):
    a,b,c=r.get((27,m),zero),s.get((43,m),zero),s.get((27,m),zero)
    assert 4*(a-b)==QQ_I(dG[44][m])
    assert 4*(a+b)==ii*dG[45][m]
    assert -8*c==QQ_I(dG[46][m])
print('all three trace identities hold')
# Structural verification term by term. D=relative lambda, U=trace lambda.
def typ(a):
    if a<24:return 'T' if a%3==2 else 'O'
    if a<56:return ('O','O','D','U')[a%4]
    return 'F'
for a,b,j,c in edges:
    u,v=sorted((typ(a),typ(b)))
    off=j<36 and (j%3 if j<12 else j%4)<2
    if (u,v) in [('D','O'),('O','T')]:assert off
    elif u==v=='O':assert j<36 and (j<12 or j%4!=3)
    elif (u,v) in [('D','F'),('F','U')]:assert j>=36 and j%2==b%2
    elif (u,v)==('F','O'):assert j>=36
    else:assert u==v=='F' and 12<=j<36
print('all matching type constraints hold',Counter(map(typ,range(72))))
for deletion in ['','UT','UD','UU','UO','UF']:
    t,d,o,f=[q-deletion.count(letter) for q,letter in zip([8,16,32,16],'TDOF')]
    d-=deletion.count('U')
    powers=[]
    for n in range(9):
        for g in range(17):
            B,W=t+n,d-n+g
            i,j=o-B-g,f-W
            if min(i,j)<0 or i%2 or j%2:continue
            U,V=i//2,j//2
            assert d-n>=6
            near=11-18-B+U+V
            y=-8-W+V
            far=11-18-B+U+6+y
            assert near<-1 and y<-6 and far<-1
            powers.append((near,y,far))
    print('delete',deletion or 'none','relaxed cases',len(powers),'worst near-R, far-y, far-R',tuple(map(max,zip(*powers))))
