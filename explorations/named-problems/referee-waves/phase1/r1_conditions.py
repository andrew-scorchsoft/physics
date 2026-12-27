"""Referee: exact check of the continuum conditions (arXiv:1403.1622 eqs even1-even3, N=1, D=4)."""
import sympy as sp
C=sp.pi/24; r6=sp.sqrt(6); R=sp.Rational
def check(b6,a6,verbose=True):
    L=len(b6); b=[sp.sympify(x)/r6 for x in b6]; a=sp.sympify(a6)/r6
    out=[]
    for k in range(3):
        out.append(sp.simplify(sum(b[n]/sp.factorial(n)*sp.gamma(n+R(k+1,2)) for n in range(L))))
    # even2:  a + 2(-1)^{2} pi/(1! 16 C) sum b psi(n+1)
    out.append(sp.simplify(a+2*sp.pi/(16*C)*sum(sp.expand_func(sp.digamma(n+1))*b[n] for n in range(L))))
    lhs=sum(b[n]/sp.factorial(n)*sp.gamma(n+R(3,2))*sp.expand_func(sp.digamma(n+R(3,2))) for n in range(L))
    rhs=2*(-1)*2/sp.pi*16*C**R(3,2)
    out.append(sp.simplify(sp.expand_log(lhs-rhs,force=True)))
    return out,[float(x) for x in out]
print("minimal BD L=3", check([4,-36,64,-32],-4))
print("L=5 claimed   ", check([R(125,32),R(-1505,32),R(1255,8),R(-1055,4),230,-80],R(-119,32)))
# general solution families
for L in (4,5):
    bs=sp.symbols('b0:%d'%(L+1)); a=sp.symbols('a')
    eq=[]
    for k in range(3): eq.append(sum(bs[n]/sp.factorial(n)*sp.gamma(n+R(k+1,2)) for n in range(L+1)))
    eq.append(a+sp.Integer(3)*sum(sp.harmonic(n)*bs[n] for n in range(L+1))) # sum b=0 kills Euler gamma; 2pi/(16C)=3
    eq.append(sum(bs[n]/sp.factorial(n)*sp.gamma(n+R(3,2))/sp.gamma(R(1,2))*(2*sum(R(1,2*j+1) for j in range(n+1))) for n in range(L+1)) + 64/sp.pi*C**R(3,2)/sp.sqrt(sp.pi))
    s=sp.solve(eq,list(bs)+[a],dict=True)[0]
    print(L,{k:sp.simplify(v*r6) for k,v in s.items()}, "(times sqrt6)")
