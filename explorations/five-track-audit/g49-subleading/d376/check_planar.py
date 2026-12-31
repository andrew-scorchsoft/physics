"""Planar two-BCC-free open chiral boundary moment contraction and handle basis.
Exact symbolic checks; numerical theta constants, not modular fitting.
"""
import sympy as S
import itertools as it
import mpmath as m
m.mp.dps=40
s,t,H,J,L,alpha,x,u,v=S.symbols('s t H J L alpha x u v',real=True)
det=H*L-J**2
M=S.Matrix([[H,J],[J,L]])
eps=S.Matrix([[0,1],[-1,0]])
# DHP 11.32, tensor at the 4 labelled insertions:
pairings=[((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))]
chans=[s,-s-t,t]
for pp,channel in zip(pairings,chans):
    val=0
    for q in it.product(range(2),repeat=4):
        N=-s*eps[q[0],q[3]]*eps[q[1],q[2]]+t*eps[q[0],q[1]]*eps[q[2],q[3]]
        val+=N*M[q[pp[0][0]],q[pp[0][1]]]*M[q[pp[1][0]],q[pp[1][1]]]
    assert S.simplify(val+2*channel*det)==0
assert S.expand(sum(-2*c**3*det/4 for c in chans)-S.Rational(-3,2)*s*t*(-s-t)*det)==0
# Every graph with ≤2 edges touching fewer than 4 labels leaves an untouched form ∮ω=0.
edges=list(it.combinations(range(4),2))
surv=[pp for pp in it.combinations_with_replacement(edges,2) if len(set(pp[0]+pp[1]))==4]
assert len(surv)==3
# Handle original Ω -> primitive integral A' change -> dualising 2nd cycle.
ell=(v-u)/2;y=(v+u)/2
O=S.Matrix([[x+S.I*y,-S.I*ell],[-S.I*ell,-x+S.I*y]])
R=S.Matrix([[1,0],[1,1]])
P=R*O*R.T
assert S.simplify(P-S.Matrix([[x+S.I*y,x+S.I*u],[x+S.I*u,2*S.I*u]]))==S.zeros(2)
Q=S.Matrix([[P[0,0]-P[0,1]**2/P[1,1],P[0,1]/P[1,1]],
            [P[0,1]/P[1,1],-1/P[1,1]]])
Y=S.simplify(Q.applyfunc(S.im));assert S.simplify(Y.det()-v/(4*u))==0
Jac=S.factor(S.Matrix([Y[0,0],Y[1,1],Y[0,1]]).jacobian([x,u,v]).det())
assert Jac==-1/(8*u**3)
# Full real chart transformation of determinant and D=4 momentum factor:
# HANDLE's positive detM is in the real eta basis, not the original omega.
# eta=((omega1+omega2),-i(omega1-omega2))/sqrt(2), det=i.
# omega''=(i*(eta2+x*eta1/u),-i*eta1/u)/sqrt(2), determinant -1/(2u).
D=S.Matrix([[S.I*x/u,S.I],[-S.I/u,0]])/S.sqrt(2)
assert S.simplify(D.det()+1/(2*u))==0
assert S.simplify(1/(4*u**3)*Y.det()**-2*D.det()**2-1/(u**3*v**2))==0
# Field-theory tropical normalization in SWY units.
g=S.symbols('g',positive=True)
gym2=2*S.pi*g;gphys2=2*gym2
N2=gphys2**2*(2*S.pi*alpha)**3/(4*S.pi)**4
assert S.simplify(N2*(-16*S.pi*g)+8*S.pi**2*g**3*alpha**3)==0
FPraw=-8*S.pi**3*alpha**2/9
FPadapted=FPraw # positive real density, no independently fixed topology-relative phase
result=S.simplify(S.Rational(1,2)*N2*(-16*S.pi*g)*S.Rational(-3,2)*FPadapted)
assert result==-16*S.pi**5*alpha**5*g**3/3
print('candidate with same overall sign and positive real chart density',result)
# Positive graph cone theta constants nonzero, including all even a,b both nonzero.
# Use raw theta characteristic series at a few finite moduli.
for vals in [(1,2,.7),(.4,.8,.2),(1.7,.5,3.1)]:
    A,B,C=map(m.mpf,vals)
    for aa,bb in it.product(list(it.product((0,1),repeat=2)),repeat=2):
        if sum(a*b for a,b in zip(aa,bb))%2:continue
        th=0
        for n1,n2 in it.product(range(-15,16),repeat=2):
            p=m.mpf(n1)+m.mpf(aa[0])/2;q=m.mpf(n2)+m.mpf(aa[1])/2
            th+=m.exp(-m.pi*(A*p*p+B*q*q+C*(p+q)**2)+m.pi*1j*(p*bb[0]+q*bb[1]))
        assert abs(m.im(th))<m.mpf('1e-35')
        assert m.re(th)>0
print('PASS full disjoint-match tensor, open adapted handle sign/Jacobian, independent sewing factor algebra, cone theta samples.')

# The same ordered theta-graph cut with four fixed adjacent external insertions:
# legs 1,2 on rail 1, legs 3,4 on rail 2. Flipping only R core rotation
# changes the topology but not the local river/edge Y_S numerator.
E=[('L1','1L'),('1R','2L'),('2R','R1'),
   ('L2','3L'),('3R','4L'),('4R','R2'),('L3','R3')]
E += [(f'{i}x',f'x{i}') for i in range(1,5)]
alpha_edge={a:b for v,w in E for a,b in ((v,w),(w,v))}
fixed=(-1,-1,1,1)
def ribbon(equal):
    V=[('L1','L2','L3'),('R1','R2','R3') if equal else ('R1','R3','R2')]
    for i,sg in enumerate(fixed,1):
        V.append((f'{i}L',f'{i}x',f'{i}R') if sg==1 else (f'{i}L',f'{i}R',f'{i}x'))
        V.append((f'x{i}',))
    sig={w[k]:w[(k+1)%len(w)] for w in V for k in range(len(w))}
    unseen=set(sig);faces=[]
    while unseen:
        p=min(unseen);f=[]
        while p in unseen:
            unseen.remove(p);f.append(p);p=sig[alpha_edge[p]]
        faces.append(tuple(q[1:] for q in f if q.startswith('x')))
    return faces
assert ribbon(False)==[('3','4','2','1'),(),()]
assert ribbon(True)==[('3','4','2','1')]
# Each cubic antisymmetric trace gives sign + for chosen cyclic word
# and − for its reversal. External insertion signs identical in both.
sg_plan=-S.prod(fixed);sg_handle=S.prod(fixed)
relative=S.Rational(sg_handle,sg_plan)
assert relative==-1
# Y_S for same edge assignments is −s in both, invariant under loop SL2/GL2 choice.
Qrail=[S.Matrix([1,0]),S.Matrix([1,0]),S.Matrix([0,1]),S.Matrix([0,1])]
def delij(i,j):return S.Matrix.hstack(Qrail[i],Qrail[j]).det()
assert -s*delij(0,3)*delij(1,2)+t*delij(0,1)*delij(2,3)==-s
assert S.simplify(relative*result)==16*S.pi**5*alpha**5*g**3/3
print('Ordered ribbon core sign:',relative,'relative-signed conditional candidate:',relative*result)
