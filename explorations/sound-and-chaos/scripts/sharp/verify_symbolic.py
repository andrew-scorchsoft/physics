# 1) e.Le identity for one scalar and arbitrary q(b),C(b), generic n (tested at n=2,3,4).  2) algebra of the proof.
import sympy as sp
b,Q=sp.symbols('b Q',positive=True)
q,C=sp.Function('q')(b),sp.Function('C')(b)
import random
for n in (2,3,4):
    d=n+1
    u=b*sp.diff(q,b)/q; ph=sp.sqrt(2*n*u)/b            # phi_b
    K=-sp.diff(C,b)*q/(Q**2*b**(n-2))
    f=sp.Function('f')(b); fb=-C*b**n/q
    D=lambda ex: sp.diff(ex,b).subs(sp.diff(f,b),fb)
    r=q*f/b**d
    X=D(r)*n*q*b**(n+2)                                  # defines U=X-Q^2 b^(2n)K/2
    U=X-Q**2*b**(2*n)*K/2
    # scalar eq (re)_b = X_phi/(q b^(n+2)), X_phi = (U_b+Q^2 b^2n K_b/2)/phi_b
    Up=D(U)/ph; Kp=sp.diff(K,b)/ph; Upp=D(Up)/ph; Kpp=sp.diff(Kp,b)/ph
    e=b*ph; w=-b*sp.diff(C,b)/C
    seq=D(r*e)-(Up+Q**2*b**(2*n)*Kp/2)/(q*b**(n+2))
    Le=-D(b*r*sp.diff(e,b))+((Upp+Q**2*b**(2*n)*Kpp/2)/(q*b**(n+2))-D(r*e**2)/n)*e
    idn=e*Le+n*sp.diff(C*(n-1+u+w),b)
    # evaluate on explicit profiles
    F=sp.Symbol('F')
    prof={q:sp.exp(b**4/3+b**3/5),C:3-b/2-b**2/7+b**5/50}
    out=[]
    for ex in (seq,idn):
        g=ex.subs(f,F).subs(prof).doit()
        out.append([sp.N(g.subs({b:sp.Rational(p,10),Q:sp.Rational(7,5),F:sp.Rational(3,7)}),30) for p in (3,7)])
    print(n,'scalar eq',[sp.N(o,3) for o in out[0]],' e.Le identity',[sp.N(o,3) for o in out[1]])
a,t=sp.symbols('alpha tau',positive=True)
t1=2*a/(1-a); eta=1-(1-a)*t/2
G=sp.expand(-sp.diff(eta**2,t)-2*sp.diff(eta,t)**2)
print('eta(t1)=',sp.simplify(eta.subs(t,t1)),' int G=',sp.simplify(sp.integrate(G,(t,0,t1))),' G(t1)=',sp.factor(sp.simplify(G.subs(t,t1))))
print('d(G e^t)/dt e^-t /(1-a) - (eta-(1-a)) =',sp.simplify((sp.diff(G,t)+G)/(1-a)-(eta-(1-a))))
print(sp.series(sp.exp(-t1),a,0,5))
