"""Leading D(-1)-D3 action with auxiliary D, rank-one dotted charge, constant flux F.
Exact graded algebra.  Tests (i) Q S0=0 at F=0; (ii) residual at F!=0 with the COMMON charge U;
(iii) residual removed only by the lambda shift (broken charge V with parameter -F.gamma)."""
import sympy as sp, itertools, sys
# --- tiny superalgebra: element = dict{ tuple(sorted odd idx): sympy poly}
odd={}; 
def O(n): odd.setdefault(n,len(odd)); return {(odd[n],):sp.Integer(1)}
def E(x): return {():sp.sympify(x)}
def add(*xs):
    r={}
    for x in xs:
        for k,v in x.items(): r[k]=r.get(k,0)+v
    return {k:sp.expand(v) for k,v in r.items() if sp.expand(v)!=0}
def mul(a,b):
    r={}
    for k,v in a.items():
        for l,u in b.items():
            if set(k)&set(l): continue
            m=list(k+l); s=1
            for i in range(len(m)):
                for j in range(i+1,len(m)):
                    if m[i]>m[j]: s=-s
            t=tuple(sorted(m)); r[t]=r.get(t,0)+s*v*u
    return {k:sp.expand(v) for k,v in r.items() if sp.expand(v)!=0}
def sc(c,a): return add({k:c*v for k,v in a.items()})
w=sp.symbols('w1:3'); v=sp.symbols('v1:3')
D=sp.Matrix(2,2,lambda i,j: sp.Symbol('D%d%d'%tuple(sorted((i+1,j+1)))))
F=sp.Matrix(2,2,lambda i,j: sp.Symbol('F%d%d'%tuple(sorted((i+1,j+1)))))
X=sp.zeros(4)
for a in range(4):
    for b in range(a+1,4): X[a,b]=sp.Symbol('X%d%d'%(a+1,b+1)); X[b,a]=-X[a,b]
Xu=sp.zeros(4)
for a,b in itertools.product(range(4),repeat=2):
    Xu[a,b]=sum(sp.LeviCivita(a,b,c,d)*X[c,d] for c in range(4) for d in range(4))/2
Pf=X[0,1]*X[2,3]-X[0,2]*X[1,3]+X[0,3]*X[1,2]
mu=[O('m%d'%A) for A in range(4)]; nu=[O('n%d'%A) for A in range(4)]
lam=[[O('l%d%d'%(a,A)) for A in range(4)] for a in range(2)]
eps=sp.Matrix([[0,1],[-1,0]])
s=sp.symbols('s1:3'); t=sp.symbols('t1:5')
def sumv(g): 
    r={}
    for x in g: r=add(r,x)
    return r
a1,a2,a3,a4,a5,k=sp.symbols('a1:6 k')
def action(Dm):
    L=E(a1*sum(Dm[i,j]*v[i]*w[j] for i in range(2) for j in range(2)))
    L=add(L,sumv(sc(a2*v[a],mul(lam[a][A],mu[A])) for a in range(2) for A in range(4)))
    L=add(L,sumv(sc(a3*w[a],mul(lam[a][A],nu[A])) for a in range(2) for A in range(4)))
    L=add(L,sumv(sc(a4*X[A,B],mul(nu[A],mu[B])) for A in range(4) for B in range(4)))
    L=add(L,E(a5*Pf*sum(v[a]*eps[a,b]*w[b] for a in range(2) for b in range(2))))
    return L
def smul(a,b): return mul(a,b)
def Q(L,shift=None,x=1,x2=1,y=1,z=1):
    """odd derivation from the left; s,t even, gamma even (commuting SUSY ghost)"""
    sl=[sum(eps[a,b]*s[b] for b in range(2)) for a in range(2)]
    tm=sumv(sc(t[A],mu[A]) for A in range(4)); tn=sumv(sc(t[A],nu[A]) for A in range(4))
    Qe={}
    for a in range(2): Qe[w[a]]=sc(s[a],tm); Qe[v[a]]=sc(s[a],tn)
    for A in range(4):
        for B in range(A+1,4):
            Qe[X[A,B]]=sc(z,sumv([sc(s[a]*t[A],lam[a][B]) for a in range(2)]+[sc(-s[a]*t[B],lam[a][A]) for a in range(2)]))
    sw=sum(sl[a]*w[a] for a in range(2)); sv=sum(sl[a]*v[a] for a in range(2))
    Qo={}
    for A in range(4):
        Qo[odd['m%d'%A]]=x*sum(Xu[A,B]*t[B] for B in range(4))*sw
        Qo[odd['n%d'%A]]=x2*sum(Xu[A,B]*t[B] for B in range(4))*sv
        for a in range(2):
            Qo[odd['l%d%d'%(a,A)]]=y*sum(D[a,b]*s[b] for b in range(2))*t[A]
            if shift is not None: Qo[odd['l%d%d'%(a,A)]]+=sum(shift[a,b]*s[b] for b in range(2))*t[A]
    r={}
    for key,c in L.items():
        for sym,im in Qe.items():
            d=sp.diff(c,sym)
            if d!=0: r=add(r,mul(im,{key:d}))
        for p,o in enumerate(key):
            r=add(r,{key[:p]+key[p+1:]:(-1)**p*c*Qo[o]})
    return r
def eqs(r):
    gens=list(w)+list(v)+[D[0,0],D[0,1],D[1,1],F[0,0],F[0,1],F[1,1]]+[X[i,j] for i in range(4) for j in range(i+1,4)]+list(s)+list(t)
    out=set()
    for c in r.values(): out|=set(sp.Poly(c,*gens).coeffs())
    return out
x,x2,y,z=sp.symbols('x x2 y z')
S=action(D)
E0=eqs(Q(S,None,x,x2,y,z))
sol=sp.solve(list(E0),[a2,a3,a5,x,x2,y],dict=True)
sol=[q for q in sol if all(q.get(u,1)!=0 for u in (a2,a3))] ; print('solution of Q S0=0:',sol)
q=sol[0]
free={a1:1,a4:1,z:1}
# fix remaining scales
sub=lambda e: sp.simplify(sp.sympify(e).subs(q).subs(free))
vals={u:sub(u) for u in (a1,a2,a3,a4,a5,x,x2,y,z)}
rest=set().union(*[c.free_symbols for c in vals.values()]); vals={k_:c.subs({r:1 for r in rest}) for k_,c in vals.items()}
print(vals); assert all(vals[u]!=0 for u in vals)
inst=lambda L:{k_:sp.expand(c.subs(vals)) for k_,c in L.items()}
kw={n:vals[u] for n,u in (('x',x),('x2',x2),('y',y),('z',z))}
assert Q(inst(action(D)),None,**kw)=={} ; print('F=0: Q_U S0 = 0  PASS')
SF=inst(action(D-F)); R=Q(SF,None,**kw)
assert R!={}
# compare with D3-gaugino coupling: lambda -> y F s t inserted in lambda (v mu + w nu)
c=vals[y]
pred=sumv([sc(c*vals[a2]*v[a]*sum(F[a,b]*s[b] for b in range(2))*t[A],mu[A]) for a in range(2) for A in range(4)]
         +[sc(c*vals[a3]*w[a]*sum(F[a,b]*s[b] for b in range(2))*t[A],nu[A]) for a in range(2) for A in range(4)])
assert add(R,sc(-1,pred))=={} ; print('F!=0: Q_U S_F = +y (F s)_a t_A (a2 v^a mu^A + a3 w^a nu^A), NONZERO, terms:',len(R))
assert Q(SF,-c*F,**kw)=={} ; print('with lambda shift -y F gamma (U+M(F)V): Q S_F = 0 PASS')

# twist Omega(-1)^{F_L}: w->v, v->-w, mu->i nu, nu->-i mu, lam->i lam, D->-D, F->-F, X->X, ghost(s t)->-i ghost
I_=sp.I
def twist(L,ghost=False):
    Om={}
    for A in range(4): Om[odd['m%d'%A]]=sc(I_,nu[A]); Om[odd['n%d'%A]]=sc(-I_,mu[A])
    for a in range(2):
        for A in range(4): Om[odd['l%d%d'%(a,A)]]=sc(I_,lam[a][A])
    rep={w[0]:v[0],w[1]:v[1],v[0]:-w[0],v[1]:-w[1]}
    for M_ in (D,F):
        for e in set(M_): rep[e]=-e
    if ghost: rep.update({s[0]:-I_*s[0],s[1]:-I_*s[1]})
    r={}
    for k_,c_ in L.items():
        m={():sp.sympify(c_).subs(rep,simultaneous=True)}
        for o in k_: m=mul(m,Om[o])
        r=add(r,m)
    return r
S0=inst(action(D)); assert twist(S0)==S0 and twist(SF)==SF; print('twist is a symmetry of S0 and S_F  PASS')
# charge covariance on every generator, and parity of constant lambda shifts N(F) gamma
g=sp.Symbol('kappa')
def cov(shift):
    ok=True
    for L in [E(z_) for z_ in list(w)+list(v)+[X[i,j] for i in range(4) for j in range(i+1,4)]]+mu+nu+[l for r_ in lam for l in r_]:
        a=twist(Q(L,shift,**kw),True); b=Q(twist(L),shift,**kw)
        ok&= add(a,sc(-1,b))=={}
    return ok
assert cov(None) and cov(-c*F); print('U and U+M(F)V are twist covariant  PASS')
assert not cov(g*eps) and not cov(g*F*eps*F); print('lambda shift kappa*gamma (order g) and order F^2 are twist-odd: FORBIDDEN  PASS')
