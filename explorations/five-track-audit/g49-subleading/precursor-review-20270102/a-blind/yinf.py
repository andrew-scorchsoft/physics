"""exact rational y->infinity limits at fixed N"""
from sympy import *
p,q,x=symbols('p q x',positive=True)
def h(N): return sum((-1)**(j+1)*binomial(N,j)*binomial(2*j-2,j-1)*(p*q)**(j-1)/(p+q)**(2*j-2) for j in range(1,N+1))
def J(r,N):
    tot=0
    for n in range(0,N+1):
        if n==r: continue
        br=expand((x-I*p)**n*(x-I*q)**r-(x-I*q)**n*(x-I*p)**r)
        s=0
        for a in range(0,r+1):   # (-i tau x)^a/a!
            s+=(-I)**a/factorial(a)*br.coeff(x,r-a)*factorial(n+a)/(p+q)**(n+a+1)
        tot+=I**(n+1)/factorial(n)*s
    return factor(simplify(1-(-I*p*q/(p-q))*tot))
def D(f,k):
    f=cancel(together(f)); res=0
    for a in range(1,int(k**.5)+1):
        if k%a: continue
        b=k//a
        al=-Rational(2*(a+b),a*b)/(2 if a==b else 1); be=-Rational(2*(a-b),a*b)
        g=al*f+be*(p*diff(f,p)-q*diff(f,q)); g=cancel(together(g)); res+=g.subs({p:a,q:b})
    return nsimplify(res)
def both(N,ks):
    dh=h(N+1)-h(N); Js=[J(r,N) for r in range(N+1)]
    w=[Rational(-1,N)**r for r in range(N+1)]
    out=[]
    for k in ks:
        c=[D(dh+1-2*j,k) for j in Js]
        out.append((k,N,c[0],sum(a*b for a,b in zip(c,w))/sum(w)))
    return out
if __name__=="__main__":
    print(factor(J(0,3)), 'expect (p^(N+2)-q^(N+2))/((p-q)(p+q)^(N+1))')
    for N in (2,3,4,5,6):
        for k,N,a,b in both(N,(1,2,3,4,6)): print(f"k={k} N={N} U(N): {a} = {float(a):.12f}   SU(N): {b} = {float(b):.12f}",flush=True)
