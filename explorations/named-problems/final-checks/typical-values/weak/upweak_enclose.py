"""Enclose the leading RMS coefficients. Python 3.9+, beside upweak.py."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from upweak import Ball, D, R, ceil, num, zero, one, Q, require, pi, series, coeffs, logball

N = 24
TINY = D//10**80
TARGET = D//10**10

def norm(A):
    return sum(z.size() for z in A)

def cut(P):
    A,err = P
    return A[:N]+[zero]*max(0,N-len(A)), err+norm(A[N:])

def translate(P,right):
    # Parent parameter x = (+/-1 + u)/2 in each half. Shift then rescale.
    A,err = P
    p = [z.l for z in A]
    q = [z.h for z in A]
    for j in range(len(A)-2,-1,-1):
        for k in range(j,len(A)-1):
            if right:
                p[k] += p[k+1]//2
                q[k] += (q[k+1]+1)//2
            else:
                p[k] -= (q[k+1]+1)//2
                q[k] -= p[k+1]//2
    U = [Ball(a>>j,-((-b)>>j)) for j,(a,b) in enumerate(zip(p,q))]
    while len(U)>1 and U[-1].size()<=TINY:
        err += U.pop().size()
    return U,err

def add(P,S):
    return [a+b for a,b in zip(P[0],S[0])], P[1]+S[1]

def mul(P,S):
    a,e = P
    b,f = S
    U = [zero]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            U[i+j] = U[i+j]+x*y
    return cut((U,ceil(e*(norm(b)+f)+f*norm(a),D)))

def certify_panel(P,S,t,h):
    if 2*h>t:
        return
    # Inputs from the cut z=-(t+h*x), |x|<=1.
    q = Q(h,t)
    logp = [logball(Ball(t,t))]+[num((-1)**(j+1)*q**j/j) for j in range(1,N)]
    A,B = cut(P),cut(S)
    X = add(B,mul(A,(logp,num(q**N/(N*(1-q))).h)))
    Y = [x*pi for x in A[0]],ceil(A[1]*pi.h,D)
    E = add(mul(X,X),mul(Y,Y))
    lower = E[0][0].l-norm(E[0][1:])-E[1]
    if lower<=0:
        return
    # Select polynomial W via midpoint division and check the residual A-E*W.
    a = [(z.l+z.h)//2 for z in A[0]]
    b = [(z.l+z.h)//2 for z in E[0]]
    w = []
    for i in range(N):
        w.append((a[i]*D-sum(w[j]*b[i-j] for j in range(i)))//b[0])
    W = [Ball(x,x) for x in w]
    U,err = mul(E,(W,0))
    residual = norm([x-y for x,y in zip(A[0],U)])+A[1]+err
    bound = ceil(residual*D,lower)
    if bound<=TARGET:
        return W,bound

def integrate_cumulative(W,e,h,c):
    # C(t+h*x) = c + h integral_{-1}^x W + error bounded by 2h e.
    P = [a.scale(h,(i+1)*D) for i,a in enumerate(W)]
    d = sum((a.scale((-1)**i) for i,a in enumerate(P)),zero)
    err = ceil(2*h*e,D)
    U = [c+d]+P
    z = zero
    for i,x in enumerate(U):
        for j in range(i%2,i+1,2):
            z = z+(x*U[j]).scale(2 if i==j else 4,i+j+1)
    # Residual in the primitive can vary with x, so integrate it absolutely.
    sqerr = ceil(2*err*(2*norm(U)+err),D)
    return sum(U,zero)+Ball(-err,err),(z+Ball(-sqerr,sqerr)).scale(h,D)

def exterior(b):
    # Rotate by -pi/8 on the upper lip and subtract terms of degree <4.
    theta = (num(2)-num(2).sqrt()).sqrt().scale(1,2)
    sin = Q(theta.l,D)
    p = Q(pi.h,D)
    from math import factorial as fact
    T = [8*p*(16*p/24)**m * fact(2*m+1)*fact(2*m)/(R**(2*m+2)*sin**(4*m+3)) for m in range(8)]
    low = sum(T[m]*sin**(4*m+3)*sum(abs(y)/(fact(k)*fact(m-k))
          for k,y in enumerate(b[:m+1])) for m in range(4))
    rem = sum(abs(y)*T[max(4,k)]/(fact(k)*fact(max(0,4-k))) for k,y in enumerate(b))
    require(low+rem<Q(1,100) and rem<Q(2,10**6))
    # |w(u)| <= 10^-6 (R/u)^10. Bound integral of the squared tail.
    return num(Q(R**3,10**12*81*17)).h

def main(name):
    b,k = coeffs(name)
    A,B,e = series(b,k)
    # Remainders in the series can be treated as errors in A,B separately.
    require(e*10**44<D)
    # Cover [0,r] by a crude bound on w from the origin expansion.
    r = D*R//2**58
    require(r*2**58==D*R)
    y = num(Q(1,2**58))
    a = Ball(0,e)
    for z in A[:1:-1]:
        a = a*y+Ball(0,z.size())
    require(a.h<=10*R**2*D and k.l>D//2)
    # With |D(z)/(kappa*z)-1|<=0.7, |w|<=10/(.5*.3)^2 < 500.
    c = k.inv()+Ball(-500*r,500*r)
    require(c.size()<=3*D)
    total = Ball(0,9*r)
    stack = [(translate((A,e),True),translate((B,e),True),0,R*D)]
    count = 0
    while stack:
        P,S,a,d = stack.pop()
        if d<=r:
            continue
        require((a+d)%2==0)
        t,h = (a+d)//2,(d-a)//2
        z = certify_panel(P,S,t,h) if a>=r else None
        if z:
            c,x = integrate_cumulative(*z,h,c)
            total = total+x
            count += 1
            continue
        require(h>0)
        for right in [True,False]:
            bounds = (t,d) if right else (a,t)
            stack.append((translate(P,right),translate(S,right),*bounds))
    total = total+Ball(0,exterior(b))
    val = (total*pi.inv().scale(1,32)).sqrt()
    print(name,"panels",count,"coefficient endpoints times 10^9",val.l*10**9//D,ceil(val.h*10**9,D),flush=True)

if __name__=='__main__':
    for name in ["K5","K7"]:
        main(name)
