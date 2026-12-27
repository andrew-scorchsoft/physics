"""Does the right-multiplication group Q8 on the D4 (Hurwitz) lattice lift to Spin(8), i.e. to the so(8)_1 CFT,
as an honest Q8 that commutes with a lift of the twist g_R = left multiplication by i?"""
import numpy as np, itertools
P={'Li':[[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]],'Lj':[[0,0,-1,0],[0,0,0,1],[1,0,0,0],[0,-1,0,0]],
   'Ri':[[0,-1,0,0],[1,0,0,0],[0,0,0,1],[0,0,-1,0]],'Rj':[[0,0,-1,0],[0,0,0,-1],[1,0,0,0],[0,1,0,0]]}
P={k:np.array(v) for k,v in P.items()}
assert all((P[a]@P[b]==P[b]@P[a]).all() for a in('Li','Lj') for b in('Ri','Rj')) and (P['Ri']@P['Rj']==-P['Rj']@P['Ri']).all()
# D4 = {x in Z^4, even sum}; these signed permutations have an even number of minus signs -> in W(D4)
assert all((v==-1).sum()%2==0 for v in P.values())
def so8(M,t):  # torus angle action x->Mx, lifted to 8 real fermions, times torus element t (units pi/4)
    O=np.zeros((8,8))
    for r in range(4):
        c=np.argmax(abs(M[r]));s=M[r,c]; a=t[r]*np.pi/4
        rot=np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]]); O[2*r:2*r+2,2*c:2*c+2]=rot@np.diag([1,s])
    return O
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1,-1]).astype(complex);I=np.eye(2)
def kr(*a):
    r=np.eye(1)
    for x in a:r=np.kron(r,x)
    return r
G=[]
for k in range(4):
    for s in(X,Y): G.append(kr(*([Z]*k+[s]+[I]*(3-k))))
def spin(O):  # averaging formula: S ~ sum_A (prod O gamma)_A X gamma_A^-1 ; use generic X
    Gp=[sum(O[b,a]*G[b] for b in range(8)) for a in range(8)]
    S=np.random.default_rng(1).normal(size=(16,16)).astype(complex)
    for a in range(8): S=(S+Gp[a]@S@G[a])/2      # projects onto S g_a = g'_a S  (g_a^2=1)
    for _ in range(3):
        for a in range(8): S=(S+Gp[a]@S@G[a])/2
    assert all(np.allclose(S@G[a],Gp[a]@S) for a in range(8))
    d=(S@S.conj().T)[0,0].real;S=S/np.sqrt(d)
    # fix phase so that S is in Spin (real structure): S C S^T = C
    return S
def rel(a,b): return a@b@np.linalg.inv(a)@np.linalg.inv(b)
def phasefree(S): # normalise phase with charge conjugation B: S = B S* B^-1
    B=kr(I,I,I,I)
    for k in range(4): B=B@G[2*k+1]
    # B G* B^-1 = +-G
    T=B@S.conj()@np.linalg.inv(B); i=np.argmax(abs(S));z=T.flat[i]/S.flat[i]; return S*np.sqrt(z)
g0=so8(P['Li'],(0,0,0,0)); g=phasefree(spin(g0))
eq=lambda a,b:np.allclose(a,b,atol=1e-7)
print("g^4 = 1:",eq(np.linalg.matrix_power(g,4),np.eye(16)),"; g^8=1:",eq(np.linalg.matrix_power(g,8),np.eye(16)))
def cands(M):
    out=[]
    for t in itertools.product(range(8),repeat=4):
        O=so8(M,t)
        if eq(O@g0,g0@O):
            S=phasefree(spin(O))
            if eq(S@g,g@S): out.append((t,S))
    return out
A,B=cands(P['Ri']),cands(P['Rj']);print("lifts commuting with g:",len(A),len(B))
sol=[(a,b) for a in A for b in B if eq(a[1]@a[1],b[1]@b[1]) and eq(rel(a[1],b[1]),a[1]@a[1]) and eq(np.linalg.matrix_power(a[1],4),np.eye(16))]
print("pairs generating an honest Q8:",len(sol))
sg=[(a,b) for a,b in sol if eq(a[1]@a[1],g@g)]
print("  of these with i^2 = g^2 exactly in Spin(8):",len(sg)); print(" example torus shifts:",[ (x[0],y[0]) for x,y in (sg or sol)[:2]])
# identify the leftover central elements (centre of Spin(8) = Z2^2 = {1,-1,w,-w})
w=np.eye(16)
for x in G: w=w@x
cen={'1':np.eye(16),'-1(v)':-np.eye(16),'w':w,'-w':-w}
name=lambda S:next((k for k,c in cen.items() if eq(S,c)),'not central')
g2=g@g; inv=np.linalg.inv(g2)
print("\nwriting i^2=g^2*x, j^2=g^2*y, [i,j]=g^2*z with x,y,z in the centre of Spin(8):")
for (t,a) in A:
    for (u,b) in B: print(t,u,"x=",name(a@a@inv)," y=",name(b@b@inv)," z=",name(rel(a,b)@inv)," [i,g]=",name(rel(a,g)))
print("same with commutation with g only required up to the centre:")
def cands2(M):
    out=[]
    for t in itertools.product(range(0,8),repeat=4):
        O=so8(M,t); c=O@g0@O.T@g0.T
        if eq(c,np.eye(8)) or eq(c,-np.eye(8)):
            S=phasefree(spin(O)); n=name(rel(S,g))
            if n!='not central': out.append((t,S,n))
    return out
seen=set()
A2,B2=cands2(P['Ri']),cands2(P['Rj'])
for t,a,n in A2:
    for u,b,m in B2:
        seen.add((n,m,name(a@a@inv),name(b@b@inv),name(rel(a,b)@inv)))
print(len(A2),len(B2));[print(s) for s in sorted(seen)]
# entries used in REPORT.md section 5: ([i,g],[j,g],x,y,z)
v,W,mW='-1(v)','w','-w'
assert (mW,W,mW,W,'1') in seen      # rank 2: both fixed by left torus shifts t with g_L t=-t, 2t = class of x or y
assert ('1','1',v,mW,'1') in seen   # rank 4, 14, 22: x,y sit in the left U(1)s
assert ('1',v,v,v,v) in seen        # rank 8: j fixed by t=(1/2,0,0,0); v=(0,0,1,0) is in a left U(1)
print("entries used in the report: found")
