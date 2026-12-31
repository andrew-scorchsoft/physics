import mpmath as m
m.mp.dps=45
pi=m.pi
def A_sum(T,l,x):
    return pi*T*x*x/l+2*m.log(2*m.sin(pi*x))+4*m.nsum(lambda n:m.sin(pi*n*x)**2/n*(m.coth(2*pi*n*l/T)-1),[1,m.inf])
def A_prod(T,l,x):
    q=m.exp(-4*pi*l/T)
    return pi*T*x*x/l+2*m.log(2*m.sin(pi*x))+4*m.nsum(lambda n:m.log(abs(1-q**n*m.exp(2j*pi*x))/(1-q**n)),[1,m.inf])
def A_theta(T,l,x):
    nome=m.exp(-2*pi*l/T)
    th=m.jtheta(1,pi*x,nome)
    dth=pi*m.jtheta(1,0,nome,1)
    return pi*T*x*x/l+2*m.log(2*pi*th/dth)
for T,l,x in [(m.mpf('4'),pi,m.mpf('.29')),(m.mpf('12'),pi,m.mpf('.71')),(m.mpf('2.3'),m.mpf('.8'),m.mpf('.41'))]:
    a=A_sum(T,l,x)
    assert abs(a-A_prod(T,l,x))<m.mpf('1e-36')
    assert abs(a-A_theta(T,l,x))<m.mpf('1e-36')
    assert abs(a-A_sum(T,l,1-x)-pi*T*(2*x-1)/l)<m.mpf('1e-36')
# independently evaluate finite Fourier energy minus exact divergent sum
T=5;l=pi;x=m.mpf('.31')
for N in (100,1000,10000):
    # elementary finite Coulomb self-energy; oscillatory tail O(1/N)
    an=pi*T*x*x/l+4*sum(m.sin(pi*n*x)**2/n*m.coth(2*pi*n*l/T) for n in range(1,N+1))-2*m.harmonic(N)
    assert abs(an-A_theta(T,l,x))<2/N
# collision expansion and long-strip normalization
for x in [m.mpf('.01'),m.mpf('.001'),m.mpf('.0001')]:
    assert abs(A_theta(5,pi,x)-2*m.log(2*pi*x))<10*x*x
for T in (100,200,400):
    # remainder at most logarithmic rather than linear, relative error shrinks
    assert abs(A_theta(T,pi,m.mpf('.31'))-m.mpf('.31')*T)<2*m.log(T)+5
print('actual DD displacement Fourier/product/theta, CP orientation, collision and long-strip limits passed')
