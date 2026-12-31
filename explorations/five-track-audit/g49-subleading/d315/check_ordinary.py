"""Two integration orders for the charge-one graded source. SymPy only."""
from itertools import product
import sympy as s
n,t,j,y=s.symbols('n t j y', real=True)
R=s.Rational
# r^p (j.hat W)^d (j^2)^u (r H)^g, m = d+2u.
def angular(m,u):
    return s.ff(2*n+1,2*u)*s.ff(2*n-2*u,m-2*u)
def Hfirst(q,m,u,g):
    return s.cancel(angular(m,u)*s.rf(3,g)/(n+R(3-q,2)))
def Wfirst(q,m,u,g):
    return s.cancel(angular(m,u)*s.rf(2*n+6,g-q))
def fact(k): return s.factorial(k)
# Denominator-free monomial angular evaluation via integrating cos(theta).
cases=0
for q in [1,2]:
    neg=R(q-3,2)
    den=s.ff(2*n+5,q)
    weights=[s.factor(den.subs(n,k)/den.subs(n,neg)*s.prod(
        (neg-i)/(k-i) for i in range(2*q+1) if i!=k)) for k in range(2*q+1)]
    for m in range(2*q+1):
        for u,g in product(range(m//2+1),range(2*q+1-m)):
            h,w=Hfirst(q,m,u,g),Wfirst(q,m,u,g)
            assert s.degree(s.cancel(den*w),n)<=2*q
            assert sum(b*w.subs(n,k) for k,b in enumerate(weights))==w.subs(n,neg)
            assert s.cancel(h*(n-neg)).subs(n,neg)==s.rf(3,q)*w.subs(n,neg)
            for k in range(6):
                if 2*k<m:
                    assert w.subs(n,k)==0 and h.subs(n,k)==0
                    continue
                ang=(fact(2*k+1)/fact(2*k-m))*s.integrate(y**(2*k-2*u),(y,-1,1))/2
                assert ang*fact(2*k+5+g-q)/fact(2*k+5)==w.subs(n,k)
                gamma=ang*fact(2+g)/2*s.gamma(k+R(3-q,2))/s.gamma(k+R(5-q,2))
                assert gamma==h.subs(n,k)
            cases+=1
    print('Transfer',q,weights)
print('Extremal monomials compared',cases)
# Independent enumeration in eighths for the uncharged light projection.
def blocks(q):
    for tau in [-1,0,1]:
        cap=4*q-8*tau
        for W,X,M,L,m in product(range(cap//2+1),range(cap//2+1),
                                range(cap//3+1),range(cap//3+1),range(cap//4+1)):
            if 2*(W+X)+3*(M+L)+4*m!=cap:continue
            if (W+M)%2 or (2*X+M-L)%4 or W+M+2*tau<0: continue
            yield W,X,M,L,m,tau
lo,hi=list(blocks(1)),list(blocks(2))
for q,terms in [(1,lo),(2,hi),(2,[tuple(a+b for a,b in zip(A,B)) for A,B in product(lo,repeat=2)])]:
    for W,X,M,L,m,tau in terms:
        if M>L:continue
        g=R(X,2)+R(L-M,4)
        p=R(W-L,2)-g
        assert g.is_Integer and g>=0 and (p-m+q)%2==0
        assert p>=m-q and p+m<=q-2*tau
        if p==m-q:assert m+g<=2*q
print('Connected upper lists',len(lo),len(hi),'before saturation and spin projection')
# BPS exponent, oscillator scaling, nonzero curvature despite two calibrations.
V=-2*s.pi/t**2*(1-s.cos(t*j/(2*s.sqrt(s.pi))))
assert s.series(V,t,0,6).removeO().expand()==-j**2/4+t**2*j**4/(192*s.pi)-t**4*j**6/(23040*s.pi**2)
assert s.simplify(28*s.pi**4/s.Integer(15)*(t/(4*s.pi**R(3,2)))**4-7*t**4/(960*s.pi**2))==0
assert s.simplify(sum(w*12/(k+R(1,2)) for w,k in [(1,0),(-2,1),(1,2)]))==R(64,5)
assert s.expand(s.rf(n+R(3,2),2)-5*(n+R(3,2))+R(15,4))==n**2-n
# Equal norm k=2 radial trace obstruction.
for v in [s.Matrix([[1,0],[0,0]]), s.eye(2)/s.sqrt(2)]:
    H=v*v.H
    assert s.trace(H)==1
    print('k=2 Tr H and Tr H²',s.trace(H),s.trace(H*H))
print('BPS normalisation, massive scaling and curvature checks passed')
