import mpmath as m
m.mp.dps = 45

def L(a,q):
    return q**a*m.lerchphi(q,1,a)

def A(q):
    t=m.sqrt(q)
    return 4*m.log(q)*m.atanh(t)-4*(m.polylog(2,t)-m.polylog(2,-t))

def DA(q):
    return 2*m.sqrt(q)*m.log(q)/(1-q)

def DDA(q):
    return m.sqrt(q)*((1+q)*m.log(q)+2*(1-q))/(1-q)**2

def B(v,q):
    return L(v,q)-L(1-v,q)

for q in map(m.mpf, ['0.001','0.09','0.37','0.88','0.995']):
    assert abs(L(m.mpf('0.5'),q)*2-4*m.atanh(m.sqrt(q)))<m.mpf('1e-38')
    assert abs(m.diff(lambda v:B(v,q),m.mpf('0.5'))-A(q))<m.mpf('1e-37')
    assert abs(q*m.diff(A,q)-DA(q))<m.mpf('1e-37')
    assert abs(q*m.diff(DA,q)-DDA(q))<m.mpf('1e-37')

for a in map(m.mpf,['0.37','0.51','0.62']):
    assert abs(m.digamma(1-a)-m.digamma(a)-m.pi*m.cot(m.pi*a))<m.mpf('1e-38')
R=lambda v:2*m.digamma(1)-m.digamma(v)-m.digamma(1-v)
assert abs(R(m.mpf('.5'))-4*m.log(2))<m.mpf('1e-38')
assert abs(m.diff(R,m.mpf('.5')))<m.mpf('1e-38')
assert abs(m.diff(R,m.mpf('.5'),2)/2-14*m.zeta(3))<m.mpf('1e-38')

# Use t=-log(q), avoiding endpoints where the displayed q expressions
# have removable 0/0 or numerical cancellation.
def integrate(f):
    return m.quad(lambda t:f(m.exp(-t)),[m.mpf('1e-12'),1,5,25,100,180])
assert abs(integrate(A)+28*m.zeta(3))<m.mpf('2e-11')
assert abs(integrate(DA)+m.pi**2)<m.mpf('3e-12')
assert abs(integrate(DDA)+2)<m.mpf('1e-20')
assert abs(A(m.mpf('0.999999999999'))+m.pi**2)<m.mpf('3e-12')
assert abs(DA(m.mpf('0.999999999999'))+2)<m.mpf('1e-20')
print('Verified fractional Green functions, first bias derivatives, digamma form factor and three Mellin moments.')

# Null Euclidean plane waves with a same-duality flux.
J=m.matrix([[0,1,0,0],[-1,0,0,0],[0,0,0,1],[0,0,-1,0]])
k1=m.matrix([1,1j,0,0]); e1=m.matrix([0,0,1,1j])
k2=m.matrix([1,-1j,0,0]); e2=m.matrix([0,0,1,-1j])
for k,e in [(k1,e1),(k2,e2)]:
    assert (k.T*k)[0]==(e.T*e)[0]==(e.T*k)[0]==0
    F=k*e.T-e*k.T
    assert F[0,1]==F[2,3]
    assert F[0,2]==-F[1,3]
    assert F[0,3]==F[1,2]
    assert F[0,1]+F[2,3]==0
assert (k1.T*J*k2)[0]==(e1.T*J*e2)[0]==-2j
print('Verified antisymmetric oscillator contraction in a physical null-wave fixture.')
