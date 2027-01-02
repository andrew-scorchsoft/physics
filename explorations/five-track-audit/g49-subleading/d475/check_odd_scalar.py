"""Exact SWY normal spin matrices, finite Grassmann polynomial checks and saturated scalar quotient."""
import itertools as it
import sympy as S
I=S.I
# SWY A.6--9.
def eps(*x):
    if len(set(x))!=len(x): return 0
    return (-1)**sum(a>b for i,a in enumerate(x) for b in x[i+1:])
eta=[]; b_eta=[]
for a in range(3):
    E=S.zeros(4); B=S.zeros(4)
    for i in range(3):
        for j in range(3): E[i,j]=B[i,j]=eps(a,i,j)
        E[3,i]=int(a==i); E[i,3]=-int(a==i)
        B[3,i]=-int(a==i); B[i,3]=int(a==i)
    eta.append(E); b_eta.append(B)
Sig=eta+[I*m for m in b_eta]
barSig=[-m for m in eta]+[I*m for m in b_eta]
for a,b in it.product(range(6),repeat=2):
    assert Sig[a]*barSig[b]+Sig[b]*barSig[a]==2*int(a==b)*S.eye(4)
for a,b,c,d in it.product(range(4),repeat=4):
    assert sum(M[a,b]*M[c,d] for M in Sig)==-2*eps(a,b,c,d)
# Gaussian integer exterior algebra, no floating operations.
def add(a,b): return (a[0]+b[0],a[1]+b[1])
def mul(a,b): return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def neg(a): return (-a[0],-a[1])
def gauss(x):
    a,b=S.expand(x).as_real_imag()
    assert a.is_Integer and b.is_Integer
    return int(a),int(b)
def expr(a): return a[0]+I*a[1]
def wedge_sign(a,b):
    if a&b: return 0
    return (-1)**sum((b&((1<<j)-1)).bit_count() for j in range(16) if a&(1<<j))
def ordered(*v):
    mask=0;sg=1
    for x in v:
        sg*=wedge_sign(mask,1<<x);mask|=1<<x
    return mask,sg
top=(1<<16)-1
L=range(4); R=range(4,8); q=range(8,12); p=range(12,16)
def gaussian(w,chi):
    bw=(-S.conjugate(w[1]),S.conjugate(w[0]))
    u=S.simplify(sum(v*S.conjugate(v) for v in w))
    # ξ=(L,R,q,p), Sodd = i(w λ q+bw λ p)+2i q χΣ p.
    A=S.kronecker_product(I*S.Matrix([[w[0],bw[0]],[w[1],bw[1]]]),S.eye(4))
    br=2*I*sum((chi[k]*Sig[k] for k in range(6)),S.zeros(4))
    B=S.zeros(8); B[:4,4:]=br; B[4:,:4]=-br.T
    M=S.BlockMatrix([[S.zeros(8),A],[-A.T,B]]).as_explicit()
    assert M.T==-M
    co={0:(1,0)}
    for i,j in it.combinations(range(16),2):
        if M[i,j]==0:continue
        z=gauss(M[i,j]);a=(1<<i)|(1<<j)
        extra={}
        for b,t in co.items():
            sg=wedge_sign(b,a)
            if sg:
                v=mul(t,z)
                extra[a|b]=v if sg==1 else neg(v)
        for k,v in extra.items():co[k]=add(co.get(k,(0,0)),v)
    Z=expr(co[top]); assert Z!=0
    assert S.simplify(Z/u**4) in (1,-1)
    cov=-M.inv()
    def mon(*v):
        a,sg=ordered(*v)
        if not sg:return S.Integer(0)
        b=top^a
        return S.simplify(sg*wedge_sign(a,b)*expr(co.get(b,(0,0)))/Z)
    def wick(*v):
        if not v:return S.Integer(1)
        if len(v)%2:return S.Integer(0)
        return S.simplify(sum((-1)**(j+1)*cov[v[0],v[j]]*wick(*(v[1:j]+v[j+1:])) for j in range(1,len(v))))
    n=0
    # Independently compare every two- and four-variable covariance coefficient.
    for deg in (2,4):
        for v in it.combinations(range(16),deg):
            assert S.simplify(mon(*v)-wick(*v))==0,(v,mon(*v),wick(*v));n+=1
    Yq=sum(w[a]*mon(q[j],4*a+j) for a in range(2) for j in range(4))
    Yp=sum(bw[a]*mon(p[j],4*a+j) for a in range(2) for j in range(4))
    assert S.simplify(Yq-4*I)==S.simplify(Yp-4*I)==0,(Yq,Yp)
    V2=sum(chi[k]*barSig[k][j,l]*(w[a]*bw[b]+bw[a]*w[b])*mon(4*a+j,4*b+l) for k in range(6) for j,l in it.product(range(4),repeat=2) for a,b in it.product(range(2),repeat=2))
    h=sum(v*v for v in chi)
    assert S.simplify(V2+16*I*h)==0
    V4=sum(eps(a,b)*mon(4*a+j,4*b+l,p[j],q[l]) for a,b in it.product(range(2),repeat=2) for j,l in it.product(range(4),repeat=2))
    assert S.simplify(V4+20/u)==0
    dv=[I*sum(eps(a,b)*mon(4*b+j,p[j]) for b in range(2) for j in range(4)) for a in range(2)]
    db=[-I*sum(eps(a,b)*mon(4*b+j,q[j]) for b in range(2) for j in range(4)) for a in range(2)]
    assert all(S.simplify(dv[a]-4*w[a]/u)==0 and S.simplify(db[a]-4*bw[a]/u)==0 for a in range(2))
    assert S.simplify(dv[0]*bw[1]+w[0]*db[1]-dv[1]*bw[0]-w[1]*db[0])==8
    for deg in (2,4):
        for v in it.combinations(range(8,16),deg): assert mon(*v)==0
    return n,Z,S.simplify(V2),S.simplify(V4)
for w,chi in [((2,0),(1,0,0,0,0,0)),((1+2*I,-2+I),(1,-2,3,1,2,-1)),((0,3*I),(0,0,0,0,0,0))]:
    print("checks, Z, V2, V4:",gaussian(w,chi))
# Exact polynomial variation of Yukawa exponent under the displayed shift.
def poly_add(P,k,*v):
    mask,sg=ordered(*v); P[mask]=P.get(mask,0)+k*sg
    if P[mask]==0: P.pop(mask,None)
V4poly={}; DY={}
for a,b in it.product(range(2),repeat=2):
    for j,l in it.product(range(4),repeat=2):
        poly_add(V4poly,eps(a,b),4*a+j,4*b+l,p[j],q[l])
        # i δω^a λ_aA q^A and i δbarω^a λ_aA p^A, in stated order
        poly_add(DY,-eps(a,b),4*b+l,p[l],4*a+j,q[j])
        poly_add(DY, eps(a,b),4*b+l,q[l],4*a+j,p[j])
assert DY=={k:-2*v for k,v in V4poly.items()}
# Six-dimensional reduced scalar class: previous rank4 + nilpotent w-shift.
m=S.symbols("m",nonnegative=True,integer=True);c=S.symbols("c",positive=True)
T=S.Matrix([[8,0,12+2*m,0,-2],[0,6,0,14+2*m,-4*c],[-2,0,-2,0,0],[0,-2,-4*c,-2,0],[0,0,0,-4*c,0],[0,0,0,0,10+2*m]])
row=S.Matrix([[6*c/(m+2),1,24*c/(m+2),3,(m+4)/(2*c),2*c/(m+2)]])
assert (row*T).applyfunc(S.simplify)==S.zeros(1,5)
assert S.factor(T[[0,2,1,4,5],:].det())==192*c*(m+2)*(m+5)
print("six-row saturated quotient: rank five, unique Gamma-moment obstruction")
