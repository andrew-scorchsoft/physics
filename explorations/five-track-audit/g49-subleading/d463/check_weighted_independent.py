"""Independent high-precision weighted lower-four residue fixture."""
import mpmath as m
m.mp.dps=45
Q=m.mpf
orbit=[Q('0.5'),Q(2),Q(-1)]
def V(p,q,x):
    N=-p**3*q**2+p**3*q*x*x+p**3*q*x-p**3*x*x-p*p*q**3-2*p*p*q*q*x*x+4*p*p*q*q*x+2*p*p*q*q-2*p*p*q*x*x-3*p*p*q*x+2*p*p*x*x+p*q**3*x*x+p*q**3*x-2*p*q*q*x*x-3*p*q*q*x+2*p*q*x**3+2*p*q*x*x-p*x**3-q**3*x*x+2*q*q*x*x-q*x**3
    return -N/(4*p*q*x*(p-q)**2*(x-1))
def lower(a,t,right):
    q=m.exp(-t); d=4*a*a
    x=4*d*q/(d+q)**2
    Y=[]
    for p in orbit:
        P=1-(d-q)/(d+q)/p
        for p0 in orbit:
            Z=4*a*q/((d+q)*(a+q/(4*a)-(a-q/(4*a))*p0))
            # Actual projective maps T and TG from cubic-cubic sewing.
            if right:
                Y.append(V(1-x/P,1-x/Z,1-x))
            else:Y.append(V(P,Z,x))
    v=m.fsum(Y)/9
    dlog=2*d*q/(d*d-q*q) if right else -1-2*q*q/(d*d-q*q)
    return (v+Q(1)/8)*dlog
def middle(x):
    Y=[]
    for i in range(4):
        y=1-x if i%2 else x
        p,q=Q(-1),Q(2)
        for _ in range(i):
            p,q=1-y/p,1-y/q;y=1-y
        Y.append(V(p,q,x))
    return -(m.fsum(Y)/4+Q(1)/8)/x
def WA(a,T):
    a=Q(a);T=Q(T);x0=16*a*a/(4*a*a+1)**2
    breaks=[0,1,3,5,8,T] if T>8 else [0,1,3,5,T]
    left=m.quad(lambda t:lower(a,t,False),breaks)
    right=-m.quad(lambda t:lower(a,t,True),breaks)
    center=m.quad(middle,[x0,Q('.5'),1-x0])
    return left,center,right,left+center+right
for a,expect in [(3,Q('.3495485979')),(5,Q('1.5793481990')),(8,Q('3.9177516424'))]:
    parts=WA(a,10)
    print(a,' '.join(m.nstr(k,19) for k in parts),flush=True)
    assert abs(parts[-1]-expect)<Q('5e-7')
print("All three author finite-T weighted fixtures independently reproduce within 5e-7 using arbitrary precision.")
