import mpmath as m
m.mp.dps=40
for Q in map(m.mpf,['0','0.15','0.4','0.8']):
    H=m.gamma((1-Q)/2)/(m.sqrt(m.pi)*m.gamma(1-Q/2))
    E=lambda x: m.sin(x/2)**(-Q)
    I=m.quad(E,[0,m.pi/2,m.pi])
    assert abs(I-m.pi*H)<(m.mpf('1e-6') if Q>0.7 else m.mpf('1e-23'))
    T=m.log(4)-m.euler-m.digamma(1-Q/2)
    d=m.mpf('1e-9')
    T_cut=m.quad(lambda x:x**(-Q/2)/(1-x),[0,m.mpf('.5'),m.cos(d/2)**2])+2*m.log(d)
    assert abs(T-T_cut)<m.mpf('1e-17')
    M=m.quad(lambda x:E(x)*(x/m.pi-1),[0,m.pi/2,m.pi])
    # Direct finite integral of the ζ derivative, split off its analytic endpoint.
    D= m.pi*Q*M-T
    D_cut=m.quad(lambda x:m.pi*Q*E(x)*(x/m.pi-1)-E(x)*m.tan(x/2),[0,m.pi/2,m.pi-d])-2*m.log(d)
    assert abs(D-D_cut)<(m.mpf('1e-6') if Q>0.7 else m.mpf('1e-14'))
    print(Q,'T=',m.nstr(T,12),'phase coefficient=',m.nstr(D,12))
for h in [m.mpf('0.01'),m.mpf('1'),m.mpf('7')]:
    # Density r exp(-h*r) is two complex independent modes.
    assert abs(m.quad(lambda r:r*r*m.exp(-h*r),[0,m.inf])/m.quad(lambda r:r*m.exp(-h*r),[0,m.inf])-2/h)<m.mpf('1e-30')
print('all checks passed')
from itertools import product
from collections import Counter
for chir in [0,1]:
    S=[a for a in product([-1,1],repeat=3) if sum(x<0 for x in a)%2==chir]
    T=[A for A in product([-1,1],repeat=5) if sum(x<0 for x in A)%2==chir]
    for a in S:
      for c in S:
        if a==c: continue
        u=tuple(-x-y for x,y in zip(a,c))
        out=Counter()
        for A in T:
          for B in T:
            if tuple(x+y for x,y in zip(A,B))!=(0,0)+u: continue
            J=1 if B[0]!=B[1] else -1
            out[sum(x*y for x,y in zip(A[2:],a)),sum(x*y for x,y in zip(B[2:],a)),J]+=1
        assert out==Counter({(-1,-1,-1):4,(1,-3,1):2,(-3,1,1):2})
for phi in map(m.mpf,['0.3','1.1','2.9']):
    z=m.exp(1j*phi); v=1/z
    assert abs((2*(1/z+1/v)-4)/(z-v)-2j*m.tan(phi/2))<m.mpf('1e-35')
print('mixed R scalar charge and angular checks passed')
prev=None
for Q in map(m.mpf,['0.05','.2','.4','.6','.8']):
    E=lambda x:m.sin(x/2)**(-Q)
    M=m.quad(lambda x:E(x)*(x/m.pi-1),[0,m.pi/2,m.pi])
    Mp=m.quad(lambda x:-m.log(m.sin(x/2))*E(x)*(x/m.pi-1),[0,m.pi/2,m.pi])
    assert M<0 and Mp<0 and M+Q*Mp<0
    assert prev is None or Q*M<prev
    prev=Q*M
print('strict phase momentum dependence checks passed')
