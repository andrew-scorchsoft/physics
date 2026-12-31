"""D371. Independent per-channel checks of the physical disk and colour maps."""
import mpmath as m
import numpy as n
m.mp.dps=50
# All scalar disk formulas in D311 units. With u=(1-sqrt(t))/(1+sqrt(t)),
# introduce rho=-log t to avoid the power-law tail in t.
for a,p in [(m.mpf('0.14'),m.mpf('2.25')),(m.mpf('0.32'),m.mpf('2.9'))]:
    def rho(r,om):
        t=m.exp(-r)
        return t**a * (-m.expm1(-r))**(-2*a-2) * m.tanh(r/4)**p * (
           (1+2*a)*(t**m.mpf('.5')+t**m.mpf('1.5'))/4 - p*t**(1+om)/2 )
    direct=sum(m.quad(lambda r:rho(r,om), [0,1,10,m.inf]) for om in (-1,1))
    exact=-p*4**(-2*a)*m.beta((1+p)/2-a,2*a)
    print('regulated direct and beta',float(direct), float(exact))
    assert abs(direct-exact)<m.mpf('1.e-37')
for p in map(m.mpf, ('-.26','.002','3.2')):
    a=m.mpf('1e-21')
    finite=-p*4**(-2*a)*m.beta((1+p)/2-a,2*a)+p/(2*a)
    assert abs(finite-p*(m.digamma((1+p)/2)-m.digamma(.5)))<m.mpf('1e-18')
sig=[n.array([[0,1],[1,0]]),n.array([[0,-1j],[1j,0]]),n.diag([1,-1])]
rng=n.random.default_rng(731)
for k in (1,2,4):
    def rand(shp):
        return rng.normal(size=shp)+1j*rng.normal(size=shp)
    z=rand((2*k,2*k))
    P=z@z.T.conj()
    pc=P.reshape(k,2,k,2).trace(axis1=0,axis2=2)
    ps=P.reshape(k,2,k,2).trace(axis1=1,axis2=3)
    I=n.eye(k)
    G=n.eye(2)
    Q=n.eye(2*k)
    def sew(A,B):
        return A@P@B+A*n.trace(B@P)
    J=[n.kron(I,s) for s in sig]
    dt=sum(sew(a,a) for a in J)
    assert n.allclose(dt,2*n.kron(ps,G)-P+2*n.kron(I,pc)-n.trace(P)*Q)
    st=sum(sew(n.kron(n.outer(i,j),s),n.kron(n.outer(j,i),s)) for i in I for j in I for s in sig)
    assert n.allclose(st,2*n.trace(P)*Q-n.kron(I,pc)+2*P-n.kron(ps,G))
    assert (k==1)==n.allclose(st,dt)
# x=s/(s+t) below delta, interior, above 1-delta.
# The lower wedge starts at s=L, the upper one at s=BL.
for d in map(m.mpf,('.12','.48')):
    L=m.mpf('1.78')
    m0=m.mpf('.008')
    B=(1-d)/d
    left=(1/B)*m.e1(m0*L)
    right=m.exp(-B*m0*L)/(m0*L)-B*m.e1(B*m0*L)
    middle=m.quad(lambda x:m.e1(m0*L*max(1,x/(1-x)))/(1-x)**2,[d,.5,1-d])
    assert abs(left+right+middle-m.exp(-m0*L)/(m0*L))<m.mpf('1.e-38')
print('All checks passed.')
