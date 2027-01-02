"""Explicit graded disc calculation, in the thesis conventions (A.9),(A.11),(A.12),(1.42).
Operators are words of elementary fields; the sign comes from sorting the odd
fields into blocks.  Every field sits at its own symbol, derivatives are taken at the end.
 1. kinetic form K(V,V')=<V(oo) Q V'(0)> for kappa^1 and for phi^mu (L0 coefficient)
 2. loop integrands a_kk(b), a_ff(b)=<B_b V(-b)V(b)V^(0,0)_{dil}(i,-i)>
 3. compares -> sign of annulus normalisation relative to the kappa^1 loop
"""
import sympy as S, itertools
# field: ('c',z) ('e',z,q) ('psi',z) ('xi',z) ('eta',z) ('dX',z)  [dX = i sqrt(2/a') dX, <dX dX>=1/z^2]
def parity(f):
    if f[0]=='e': return f[2]%2
    return {'c':1,'psi':1,'xi':1,'eta':1,'dX':0}[f[0]]
ORDER={'c':0,'e':1,'psi':2,'xi':3,'eta':3,'dX':4}
def corr(w):
    """<w>, small Hilbert space; c c c e^{-2phi} = z12 z13 z23"""
    idx=sorted(range(len(w)),key=lambda i:(ORDER[w[i][0]],i))
    odd=[i for i in idx if parity(w[i])]
    sg=1
    for a in range(len(odd)):
        for b in range(a+1,len(odd)):
            if odd[a]>odd[b]: sg=-sg
    W=[w[i] for i in idx]
    c=[f for f in W if f[0]=='c'];e=[f for f in W if f[0]=='e'];p=[f for f in W if f[0]=='psi']
    gh=[f for f in W if f[0] in('xi','eta')];x=[f for f in W if f[0]=='dX']
    if len(c)!=3 or sum(f[2] for f in e)!=-2: return S.Integer(0)
    r=S.Integer(sg)*(c[0][1]-c[1][1])*(c[0][1]-c[2][1])*(c[1][1]-c[2][1])
    for a in range(len(e)):
        for b in range(a+1,len(e)):
            r*=(e[a][1]-e[b][1])**(-e[a][2]*e[b][2])
    def pf(L,f):
        if not L: return S.Integer(1)
        t=0
        for k in range(1,len(L)):
            t+=(-1)**(k-1)*f(L[0],L[k])*pf(L[1:k]+L[k+1:],f)
        return t
    def sym(L,f):
        if not L: return S.Integer(1)
        return sum(f(L[0],L[k])*sym(L[1:k]+L[k+1:],f) for k in range(1,len(L)))
    r*=pf(p,lambda a,b:1/(a[1]-b[1]))
    r*=pf(gh,lambda a,b:0 if a[0]==b[0] else 1/(a[1]-b[1]))
    r*=sym(x,lambda a,b:1/(a[1]-b[1])**2)
    return r
z=S.symbols('z0:12'); b=S.symbols('b',positive=True); Z=S.symbols('Z',positive=True)
def ev(expr,ders,sub):
    for s in ders: expr=S.diff(expr,s)
    # merge points sequentially (limits are regular after differentiation)
    expr=S.cancel(S.together(expr))
    return S.simplify(expr.subs(sub,simultaneous=True))
# --- kinetic forms ---
# V_phi = c e^{-phi} psi ; c0 V_phi = dc c e^{-phi} psi
Kphi=ev(corr([('c',z[0]),('e',Z,-1),('psi',Z),('c',z[1]),('c',z[2]),('e',0,-1),('psi',0)]),[z[1]],{z[0]:Z,z[1]:0,z[2]:0})
# V_k = c dc e^{-2phi} dxi ;   Q V_k = residue at w=0 of  -b eta deta e^{2phi}(w) V_k(0)  = -2 c eta (derived in text, rechecked here)
w=S.symbols('w')
def QVk_coeff():
    # b(w) c dc(0) -> dc/w - c/w^2 ; eta deta(w) dxi(0) -> eta(w)*(-2/w^3) - deta(w)/w^2 ; e^{2phi}e^{-2phi}->w^4
    # coefficient of c(0) eta(0): -(-1/w^2)*(-2/w^3)*w^4 -> residue
    return S.residue(-(-1/w**2)*(-2/w**3)*w**4,w,0)
q=QVk_coeff()
Kk=q*ev(corr([('c',z[0]),('c',z[1]),('e',Z,-2),('xi',z[2]),('c',0),('eta',0)]),[z[1],z[2]],{z[0]:Z,z[1]:Z,z[2]:Z})
print('K_phi/L0 =',Kphi,'  Q V_kappa =',q,'c eta ;  K_kappa =',Kk,' => P_kappa=1/2 implies P_phi = ',S.Rational(1,2)*Kk/Kphi,'/L0')
# --- loop integrands ; V00 doubled = -e_{mn}(c dX^m + eta e^phi psi^m)(i)(c dX^n + eta e^phi psi^n)(-i)
I=S.I
v0={-1:-1,1:1}; vp=2*b/(1+b**2)   # vector field of B_beta at -b, +b and its derivative
edotd=2*S.sqrt(2); pref=I/S.sqrt(2)*(-1)
def loop_phi():
    # B_b acting on [c e psi](-b)[c e psi](b); c's at +-i not touched
    tail=[('c',I),('dX',I),('c',-I),('dX',-I)]
    A=corr([('e',-b,-1),('psi',-b),('c',b),('e',b,-1),('psi',b)]+tail)*v0[-1]
    B=corr([('c',-b),('e',-b,-1),('psi',-b),('e',b,-1),('psi',b)]+tail)*v0[1]*(-1)
    return S.simplify(pref*edotd*(A+B))
def loop_k():
    tail=[('eta',I),('e',I,1),('psi',I),('eta',-I),('e',-I,1),('psi',-I)]
    def kk(c1,c2): # c1,c2 : lists of c-symbols at -b and b
        return corr([('c',s) for s in c1]+[('e',-b,-2),('xi',z[8])]+[('c',s) for s in c2]+[('e',b,-2),('xi',z[9])]+tail)
    sub={z[0]:-b,z[1]:-b,z[2]:b,z[3]:b,z[8]:-b,z[9]:b}
    d=[z[8],z[9]]
    # c dc(-b) -> v dc - v' c
    t =v0[-1]*ev(kk([z[1]],[z[2],z[3]]),[z[1],z[3]]+d,sub)-vp*ev(kk([z[0]],[z[2],z[3]]),[z[3]]+d,sub)
    # passing B through V_k(-b) which is odd
    t+=-(v0[1]*ev(kk([z[0],z[1]],[z[3]]),[z[1],z[3]]+d,sub)-vp*ev(kk([z[0],z[1]],[z[2]]),[z[1]]+d,sub))
    return S.factor(S.simplify(pref*edotd*t))
ak=loop_k(); af=S.factor(loop_phi())
print('a_kappa kappa =',ak,'   thesis (2.114): 2(1-b^2)^2/(b^2(1+b^2)) ; ratio',S.simplify(ak/(2*(1-b**2)**2/(b**2*(1+b**2)))))
print('a_phi phi (per mu) =',af,'   ratio to -(1+b^2)/(2b^2):',S.simplify(af/(-(1+b**2)/(2*b**2))))
