from alg import *
def esum(f): return add(*[sc(s,f(a,b)) for a,b,s in EPS])
half=Fraction(1,2)
def sym(Xa): # build triplet from function (a,b)->poly, symmetrised
    return {(a,b):sc(half,add(Xa(a,b),Xa(b,a))) for a in (0,1) for b in (0,1)}
def dot(X,Y): # -2 eps eps X Y ; M.M=N^2
    return sc(-2,add(*[sc(s*t,mul(X[a,b],Y[c,d])) for a,c,s in EPS for b,d,t in EPS]))
y=lambda a,A:V(f'y{a}{A}')
lam=lambda a,A:V(f'l{a}{A}')
N=esum(lambda a,b:mul(V(f'b{a}'),V(f'w{b}')))
M=sym(lambda a,b:mul(V(f'b{a}'),V(f'w{b}')))
F={(0,0):V('F00'),(0,1):V('F01'),(1,0):V('F01'),(1,1):V('F11')}
# lambda*^{aA} D_{ab}eps^{bc}y_{cA}=  D_{ab} * (ls^{aA} eps^{bc} y_cA);  write as dot(D,L)
def Lraw(a,b): # upper a b
    return add(*[mul(V(f'ls{a}{A}'),sc(s,y(c,A))) for A in range(4) for bb,c,s in EPS if bb==b])
# dot(D,L)=-2 eps^{ac}eps^{bd}D_ab L_cd => want =sum D_ab Lraw^{ab}: L_cd=-1/2 eps-lowered
Low={}
for c in (0,1):
  for d in (0,1):
    # -2 eps^{ac}eps^{bd} L_cd = Lraw^{ab}; a=1-c,b=1-d
    a,b=1-c,1-d; s=perm_sign((a,c))*perm_sign((b,d))
    Low[c,d]=sc(Fraction(-1,2)*s,add(sc(half,Lraw(a,b)),sc(half,Lraw(b,a))))
L=Low
CH2=add(mul(chi(0,1),chi(2,3)),sc(-1,mul(chi(0,2),chi(1,3))),mul(chi(0,3),chi(1,2))) # Pfaffian
mu=lambda A:V(f'm{A}'); nu=lambda A:V(f'n{A}')
def contr(f): return add(*[f(A) for A in range(4)])
def pieces():
    P={}
    ML={k:add(M[k],L[k]) for k in M}
    c=V('c')
    P['quad']=dot(ML,ML); P['FI']=dot(F,ML)
    P['x2N']=mul(CH2,N)
    P['xnm']=add(*[prod(chi(A,B),nu(A),mu(B)) for A in range(4) for B in range(4)])
    P['lmb']=contr(lambda A:esum(lambda a,b:prod(lam(a,A),mu(A),V(f'b{b}'))))
    P['lnw']=contr(lambda A:esum(lambda a,b:prod(lam(a,A),nu(A),V(f'w{b}'))))
    # antifield terms: (s phi)*phi^*  (ordering fixed here)
    P['gauge']=mul(c,add(*[mul(V(f'w{a}'),V(f'ws{a}')) for a in (0,1)],*[sc(-1,mul(V(f'b{a}'),V(f'bs{a}'))) for a in (0,1)],
                         *[mul(mu(A),V(f'ms{A}')) for A in range(4)],*[sc(-1,mul(nu(A),V(f'ns{A}'))) for A in range(4)]))
    P['sw']=add(*[prod(y(a,A),mu(A),V(f'ws{a}')) for a in (0,1) for A in range(4)])
    P['sb']=add(*[prod(y(a,A),nu(A),V(f'bs{a}')) for a in (0,1) for A in range(4)])
    P['sx']=add(*[mul(esum(lambda a,b:add(mul(y(a,A),lam(b,B)),sc(-1,mul(y(a,B),lam(b,A))))),V(f'xs{A}{B}')) for A,B in PAIRS])
    P['sm']=add(*[prod(chit(A,B),esum(lambda a,b:mul(y(a,B),V(f'w{b}'))),V(f'ms{A}')) for A in range(4) for B in range(4)])
    P['sn']=add(*[prod(chit(A,B),esum(lambda a,b:mul(y(a,B),V(f'b{b}'))),V(f'ns{A}')) for A in range(4) for B in range(4)])
    yy=lambda A,B:esum(lambda a,b:mul(y(a,A),y(b,B)))
    P['sc']=mul(add(*[mul(chit(A,B),yy(A,B)) for A in range(4) for B in range(4)]),V('cs'))
    P['mn']=add(*[sc(perm_sign((A,B,C,D)),prod(yy(C,D),V(f'ms{A}'),V(f'ns{B}'))) for A in range(4) for B in range(4) for C in range(4) for D in range(4) if perm_sign((A,B,C,D))])
    return P
if __name__=='__main__':
    import sympy as sp
    P=pieces()
    names=[k for k in P if k not in('quad','gauge','sw','sb','sx')]
    syms={k:sp.Symbol(k) for k in names}
    fixed={'quad':sp.Rational(1,2),'gauge':1,'sw':1,'sb':1,'sx':1}
    al={**syms,**fixed}
    eq=set()
    ks=list(P)
    for i,k in enumerate(ks): assert all(sp.sympify(v)==0 for v in Delta(P[k]).values()) or print('Delta',k,Delta(P[k]))
    tot=defaultdict(int)
    for k in ks:
        for l in ks:
            for m,v in brS(P[k],P[l]).items(): tot[m]+=sp.Rational(v.numerator if hasattr(v,'numerator') else v, v.denominator if hasattr(v,'denominator') else 1)*al[k]*al[l]
    for v in tot.values():
        v=sp.factor(v)
        if v!=0: eq.add(v)
    print(len(eq)); 
    eqs=list(eq)
    for e in eqs: print(e)
    print(sp.solve(eqs,list(syms.values()),dict=True))
