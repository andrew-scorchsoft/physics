"""Finite volume upper bound and count lower bound in SEPARATION.md.

Python 3.10+ with python-flint 0.9.0. All acceptance tests use integers
or real balls. No samples, files or stored quadrature data are inputs.
"""
from flint import arb, arb_poly, ctx
from math import factorial as fac, comb
ctx.prec=480
n=512
b=[arb(x)/79403 for x in (80000,-893010,2729690,-4341160,3760800,-1336320)]


def series():
    # Multiplying coefficient j by w[j] makes cone convolution a shifted product.
    w=[fac(2*j)*fac(2*j+1) for j in range(n)]
    f=[sum(b[i]*(-1)**(j-i)*comb(j,i) for i in range(min(5,j)+1))/fac(j) for j in range(n)]
    def inv(f):
        k=[f[i]*w[i] for i in range(n)]
        u=[]
        for j in range(n):
            u.append(k[j]+12*sum(x*y for x,y in zip(k,reversed(u))))
        return [u[j]/w[j] for j in range(n)]
    r=inv(f)
    a=(arb_poly(r)**2).coeffs()[:n]
    v=inv(a)
    for co,c,m in [(r,2,60),(v,4,4000)]:
        assert all(abs(a)*fac(i)<arb(m)*c**i for i,a in enumerate(co))
        assert m*arb(40*c)**n/fac(n)*2 < arb("1e-33")
    return arb_poly(v),arb_poly(r)



def ranges():
    # Translate before interval evaluation to control large cancellations.
    v,r=series()
    tail=arb("1e-32")
    vals=[]
    for i in range(160):
        x=arb_poly([arb(2*i+1)/8,1])
        P,Q=v(x),r(x)
        for j in range(32):
            d=arb((2*j-31)/256,1/256)
            assert abs(Q(d)) + tail < arb('1.10'), (i,j,Q(d))
            vals.append(up((P(d)+tail)*scale))
    return vals



def up(x):
    return int(x.upper().ceil().unique_fmpz())


def down(x):
    return int(x.lower().floor().unique_fmpz())
scale=1<<64
D=1024
G=256
byte=72


def mul(a,b):
    # Exact nonnegative polynomial product, using a carry-free integer encoding.
    assert min(a)>=0 and min(b)>=0 and sum(a)*sum(b)<(1<<(8*byte))
    def pack(lst):
        return int.from_bytes(b''.join(x.to_bytes(byte,'little') for x in lst),'little')
    c=(pack(a)*pack(b)).to_bytes((len(a)+len(b)-1)*byte,'little')
    return [int.from_bytes(c[j:j+byte],'little') for j in range(0,len(c),byte)]


def pulse(power):
    # Lower and upper masses on a uniform grid from monotonicity on each half.
    def phi(i):
        d=arb(i)/D
        return arb(0) if i==0 else (-power*(d*(1-d)).log()**2).exp()
    p=[phi(i) for i in range(D//2+1)]
    a,b=[down(x*scale/D) for x in p[:-1]], [up(x*scale/D) for x in p[1:]]
    return a+a[::-1],b+b[::-1]


def coords(p,q,sign,shift,order=0):
    a=mul(p,q[::-1])
    N=(shift+1)**2*G
    m=[0]*(N+1)
    for j,wt in enumerate(a):
        h=j+1-D
        i=((h+shift*D)**2*G)//D**2
        if order:
            d=arb(h)/D
            cap=12*((1+d+arb(1)/D)**2/2+(1-abs(d)+arb(1)/D)**2/6)/(7+d-arb(1)/D)**2
            assert 0<cap<1
            keep=(1-cap)**order-arb(order*(order-1))/20
            wt=max(0,down(wt*keep))
        m[i if sign>0 else N-i]+=wt
    return m


def weights(p,q,order=0):
    # distribution of s=t²-x²-y²-z²
    t=coords(p,q,1,4,order)
    x=coords(p,q,-1,4)
    y=coords(p,q,-1,0)
    return mul(mul(y,y),mul(t,x))


def check(T,L,v):
    eps=1/L**2
    R=arb(25)/D+arb(4)/G
    p,P=pulse(1)
    q,Q=pulse(2)
    A=(arb(sum(q))/scale)**4
    B=(arb(sum(P))/scale)**4
    B2=(arb(sum(Q))/scale)**4
    zz=T**4 * B**2/A
    m0=arb(0)
    bounds={}
    for j in range(-27*G,25*G+1):
        s=arb(j)/G
        if s+R<=0 or s-R>16:continue
        low=arb(0) if not s>R else arb.pi()/24*(s-R)**2
        high=arb.pi()/24*T**4*(s+R)**2
        assert high<40
        bounds[j]=(low,high)
    # density upper
    maxv={j:max(v[down(lo*128):up(hi*128)+1]) for j,(lo,hi) in bounds.items()}
    def calc(p,q,norm):
        w=weights(p,q)
        return sum(y*w[27*G+j] for j,y in maxv.items())/arb(scale**9)/norm
    aa=calc(Q,Q,A**2)
    ab=calc(Q,P,A*B)
    bb=calc(P,P,B**2)
    upper=(aa.sqrt()+2*(ab*zz/eps).sqrt()+bb.sqrt()*zz/eps)**2
    print('Volume upper', upper.str(9))
    # count lower
    for k in range(1,5):
        e=arb((1+eps)/2,((1-eps)/2).upper())
        coef=sum(b[i]*comb(k,i)*e**i*(1-e)**(k-i) for i in range(k+1))+k*e*b[0]**2
        assert not coef.contains(0)
        w=weights(q,q,k)
        def val(r):
            return r**k*(-r).exp()/fac(k)
        mass=sum(min(val(llo).lower(),val(hhi*L**2).lower())*w[27*G+j] for j,(llo,hhi) in bounds.items())
        term=mass/scale**8/(B2**2)*(-2*(T**4)*L**2).exp()*abs(coef).lower()**2
        print('term',k,float(term))
        m0+=term
    lower=m0-(zz*arb("1.1")/eps)**2
    print('Count lower',lower.str(9),'ratio lower',(lower/upper).sqrt().str(8))
    assert upper<arb('0.956') and lower>arb('3.95')
    assert lower>arb('2.03')**2*upper


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run without -O so the bounds are verified.")
    v=ranges()
    ctx.prec=100
    check(arb('1.01'),arb('1.01'),v)
