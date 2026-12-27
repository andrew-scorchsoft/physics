"""Enclose the largest real part of the mean transform on a vertical line.
Run with python3 -I d48mean.py K5 1.38, alongside d48direct.py.
"""
import sys
from pathlib import Path
from math import factorial
from fractions import Fraction as Q
sys.path.insert(0, str(Path(__file__).resolve().parent))
from d48direct import I,D,num,pi,ln2,one,zero,gamma,harmonics

COEFF = {
    'K5':'1 -11.162625 34.121125 -54.2645 47.01 -16.704',
    'K7':'1 -9.4855703125 23.463140625 -27.0155703125 13.553 -7.028 15.844 -10.331'
}
L = pi.scale(1,24)
R = 128
M = 180


def rat(x):
    return num(x.numerator,x.denominator)


def require(ok):
    if not ok:
        raise ArithmeticError("Certificate failed")


def phase(x):
    if x > 2:
        return pi.scale(1,2)-phase(1/x)
    offset = zero
    if x > Q(1,2):
        offset = pi.scale(1,4)
        x = (x-1)/(x+1)
    z = rat(x)
    w = z*z
    for i in range(72):
        term = z.scale(1,2*i+1)
        offset = offset+term if i % 2 == 0 else offset-term
        z = z*w
    err = max(abs(z.l),abs(z.h))
    return offset + I(-err,err)


def mul(u,v):
    a,b = u
    c,d = v
    return a*c-b*d,a*d+b*c


def logabs(x):
    k = 0
    while x.h > D:
        x = x.scale(1,2)
        k += 1
    return x.log()+ln2.scale(k)


def data(label):
    a = list(map(Q,COEFF[label].split()))
    normal = 3*sum(c*sum(Q(1,i) for i in range(1,j+1)) for j,c in enumerate(a))
    b = [v/normal for v in a]
    require(max(map(abs,b)) < 55 and len(b)<=8)

    # Cauchy bound on 4 pi int x |f(x)| dx, weight exp(-v/4).
    m = Q(1)
    total = Q(0)
    for k in range(2*len(b)-1):
        total += m*sum(x*y/(factorial(i)*factorial(j))
                       for i,x in enumerate(b) for j,y in enumerate(b) if i+j==k)
        m *= Q(4*k+2,7)
    c2 = pi*pi*rat(total)*num(48)*(num(4,7).sqrt())
    require(0 < c2.l and c2.h < 19**2*D)

    hh = [harmonics(False),harmonics(True)]
    bases = [one,pi.sqrt()]
    terms = []
    for k in range(M):
        half = (k % 2 == 0)
        h = hh[half]
        g = bases[half]
        bases[half] = g.scale(k+1,2)
        a0 = a1 = zero
        for n,value in enumerate(b):
            w = g*rat(value)
            a0 = a0+w
            a1 = a1+w*h[n+k//2]
            g = g.scale(2*n+k+1,2*n+2)
        if k == 0:
            terms.append((a0,zero))
            continue
        c = gamma.scale(3,2)-hh[0][k]-hh[0][k-1]
        if half:
            c = c-ln2
        scale = (R**k,factorial(k)*factorial(k-1))
        terms.append(((a0*c+a1.scale(1,2)).scale(*scale),a0.scale(*scale)))
    # Uniform integrated absolute series remainder, inside the prefactor.
    tail = Q(4*8*55*(3*M+40)*factorial(M//2+7)*R**M,factorial(M)*factorial(M-1))
    return terms,rat(tail).h


def realpart(s,w,info):
    terms,err = info
    q2 = rat(s*s-w*w),rat(2*s*w)
    norm = rat(s*s+w*w)
    root = L.sqrt()
    z = mul(q2, (one/root.scale(4*R),zero))
    logs = logabs(norm/root.scale(4)),phase(w/s).scale(2)
    a,b = zero,zero
    for c,d in reversed(terms):
        a,b = mul((a,b),z)
        a = a+c+d*logs[0]
        b = b+d*logs[1]
    a = a+I(-err,err)
    b = b+I(-err,err)
    return (a*q2[0]+b*q2[1])*(pi/(norm*norm*root))


def certify(label,point):
    s = Q(point)
    require(1 <= s <= 2)
    info = data(label)
    peak = realpart(s,Q(0),info)
    require(peak.l*3 > D)
    x = Q(1,50)
    h = realpart(s,x,info)
    # Taylor comparison on [0,x].
    require(peak.l-h.h > rat(190*x**4/s**6).h)
    # Interpolation certificate on [x,12].
    stack = [(x,Q(12),h.h,realpart(s,Q(12),info).h)]
    count = 0
    while stack:
        a,b,u,v = stack.pop()
        if max(u,v)+rat(114*(b-a)**2/(8*s**4)).h < peak.l:
            continue
        require(count < 5000 and max(u,v)<peak.l)
        mid = (a+b)/2
        y = realpart(s,mid,info).h
        stack += [(a,mid,u,y),(mid,b,y,v)]
        count += 1
    print(label,point,peak.show(),"interpolation intervals",count+1,flush=True)


if __name__ == '__main__':
    if len(sys.argv)>1:
        certify(*sys.argv[1:])
    else:
        certify("K5","1.38")
        certify("K7","1.28")
