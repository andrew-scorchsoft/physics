"""Certify early signed damping in the fixed-duration zero-noise limit."""
from math import comb, factorial as fac
from fractions import Fraction as Q
from flint import arb, arb_mat, ctx
from primitive import RULES, require, ball, primitive

SCALE = 10**8


def layer(layers):
    c = arb.pi()/24
    a = [Q(v) for v in RULES[layers].split()]
    F = 3*sum(x*sum(Q(1,j) for j in range(1,k+1)) for k,x in enumerate(a))
    d = {0:arb(1)}
    for n in range(6):
        h = sum(x*(-1)**(n-j)*comb(n,j) for j,x in enumerate(a) if j<=n)
        d[2*n+2] = -arb.pi()*c**n*ball(h/F)/(2*fac(n)*(2*n+1)*(2*n+2)**2*(2*n+3))
    # Bound the remaining absolute Taylor terms with and without a derivative.
    err = arb(0)
    der = arb(0)
    for j,x in enumerate(a):
        n = max(j,6)
        first = arb.pi()*c**n*ball(abs(x/F))/(2*fac(j)*fac(n-j)*(2*n+1)*(2*n+2)**2*(2*n+3))
        err += 2*first
        der += 2*(2*n+2)*first
    require(err<arb('1e-6'))
    require(sum(abs(v) for v in d.values())+err<arb('1.2'))
    require(sum(abs(v)*l for l,v in d.items())+der<arb('0.5'))
    return d


def matrices(p,d):
    # Coefficients I(u,v) of the polynomial approximation on u>=2 and u<2.
    n = len(p)
    full = [[arb(0) for _ in p] for i in p]
    part = [[arb(0) for _ in p] for i in range(2*n+2*max(d)+3)]
    for j,w in enumerate(p):
        for k in range(j+1):
            y = w*comb(j,k)*(-1)**(j-k)
            for l,g in d.items():
                m = j-k+l
                q = y*g
                for h in range(k+1,j+1):
                    r = j-h+l
                    full[h][k] += (q*comb(j,h)*(-1)**(j-h)*2**(r+m+3)*
                                   fac(r)*fac(m)*(h-k)/fac(r+m+3))
                s = m+2
                for i in range(s+1):
                    a = comb(s,i)*(s-1)+(comb(s-1,i-1)*s if i else 0)
                    part[i+l+j+1][k] += (q*fac(j)*fac(i+l)*a*2**(s-i)*(-1)**i/
                                           (s*(s-1)*fac(i+l+j+1)))
    for h in range(n):
        for k in range(h):
            full[k][h] = -full[h][k]
    return arb_mat(full),arb_mat(part)


def powers(a,b,N,n):
    m = []
    for i in range(a,b+1):
        r = arb(i)/N
        v = [arb(1)]
        for k in range(1,n):
            v.append(v[-1]*r)
        m.append(v)
    return arb_mat(m)


def knots(A,B,N,t0,t1):
    v0 = t0
    v1 = t1+(2*t1+3*N//2)//5
    u0 = t0-(2*t0+3*N//2)//5
    vs = powers(v0,v1,N,A.ncols()).transpose()
    f = (powers(max(u0,2*N),t1,N,A.nrows())*A)*vs
    p = (powers(u0,2*N-1,N,B.nrows())*B)*vs if u0<2*N else None
    values = {}
    for t in range(t0,t1+1):
        for r in range(0,(2*t+3*N//2)//5+1):
            u,v = t-r,t+r
            y = f[u-max(u0,2*N),v-v0] if u>=2*N else p[u-u0,v-v0]
            z = y*arb.pi()*SCALE/4
            q = round(float(z))
            require(abs(z-q)<1)
            values[t,r] = q
    return values


def quantile(cells,twice_half):
    total = 0
    for v,w in sorted(cells):
        total += 2*w
        if total>twice_half:
            return v
    raise ArithmeticError('insufficient certified mass')


def enclose(A,B,N,a,b):
    # Ignore partial cells at the tube boundary. Require strictly more than
    # half of the FULL bin volume separately for the two bounds.
    t0,t1 = a*N//10,b*N//10
    val = knots(A,B,N,t0,t1)
    result = []
    for lo in range(t0,t1,N//5):
        hi = lo+N//5
        volume = lambda t: Q(5,8)*(Q(2*t,5)+Q(3*N,10))**4
        total = volume(hi)-volume(lo)
        # pi/4 times knot approximation plus bilinear interpolation bounds
        err = 1+int((Q(3,10**6)+Q(79,100)*2*Q(hi,N)*Q(11,10)*12/(4*N*N))*SCALE)+1
        lower,upper = [],[]
        for t in range(lo,hi):
            for r in range(1,(2*t+3*N//2)//5):
                z = [(val[t+i,r+j],r+j) for i in [0,1] for j in [0,1]]
                w = (r+1)**3-r**3
                # Bound in multiples of 1e-5 by flooring the lower value.
                lower.append((max((err-v)*N//(1000*rj)+1 for v,rj in z),w))
                upper.append((max((err+v)*N//(1000*rj)+1 for v,rj in z),w))
        left,right = -quantile(lower,total),quantile(upper,total)
        require(left<=right)
        result.append((left,right))
    print('bins',a,b,'units 1e-5',result,flush=True)
    return result


def certify(layers,N):
    ctx.prec = 384
    p = primitive(layers,53)
    d = layer(layers)
    A,B = matrices(p,d)
    print('coefficients ready',layers,flush=True)
    early = enclose(A,B,N,24,38)
    late = enclose(A,B,N,50,62)
    bound = lambda z: [Q(sum(f(a,b)**2 for a,b in z),len(z)*10**10)
                      for f in (lambda a,b:max(a,-b,0),lambda a,b:max(abs(a),abs(b)))]
    x,y = bound(early),bound(late)
    print(layers,'K1,K3',*[float(u)**.5 for u in x+y],flush=True)
    require(0 < y[0] <= y[1] < Q(9,25)*x[0])


if __name__=='__main__':
    for layers in (6,8):
        certify(layers,100)
