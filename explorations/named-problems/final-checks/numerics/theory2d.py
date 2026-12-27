"""Exact 2D second moments at density 1, by routes that don't use the authors' code.
direct kernel: E K^2 = (1/4) sum_n Poisson(V) L_n(x)^2, and its large-tau form e^x/(4 pi m tau)(1+e^{-2x} sin 2 m tau), x=m^2/2.
insertion: m = g^2 + rho a.. renewal equation, solved here (a) as a power series and (b) by its pole."""
import mpmath as mp
mp.mp.dps=60
def direct(tau,m=1.,rho=1.):
    x=mp.mpf(m)**2/(2*rho); V=mp.mpf(rho)*tau**2/2; N=int(V+20*mp.sqrt(V)+60); L0,L1=mp.mpf(1),1-x; w=mp.e**-V; s=w*L0**2; mean=w*L0
    for n in range(1,N):
        w*=V/n; s+=w*L1**2; mean+=w*L1; L0,L1=L1,((2*n+1-x)*L1-n*L0)/(n+1)
    lead=mp.e**x/(4*mp.pi*m*tau)*(1+mp.e**(-2*x)*mp.sin(2*m*tau)); return s/4,lead,mean/2
def inserted(tau,m=1.,rho=1.,M=700):
    # G=(1/2)J0; m2 = G^2 + m^4/rho G^2*m2 ; w=rho tau^2/2, w^i/i!^2 * w^j/j!^2 = w^(i+j+1)/(i+j+1)!^2 /rho... with d^2x density rho
    mu=mp.mpf(m)**2/rho; F=[mp.factorial(k) for k in range(M+1)]
    q=[(-mu)**k*mp.binomial(2*k,k)/F[k]**2/4 for k in range(M)]          # J0(2 sqrt z)^2 = sum (-1)^k C(2k,k) z^k/k!^2, z=mu w /... z=m^2tau^2/4=mu w/2
    q=[q[k]/2**k*F[k]**2 for k in range(M)]                                 # coefficient of w^k/k!^2
    b=[mu**2*t for t in q]; r=[mp.mpf(0)]*M
    for n in range(M): r[n]=q[n]+mp.fsum(b[k]*r[n-1-k] for k in range(n))
    w=mp.mpf(rho)*mp.mpf(tau)**2/2; return mp.fsum(r[n]*w**n/F[n]**2 for n in range(M))
def rate(m=1.,rho=1.):
    a=mp.mpf(m)**2/(2*rho); f=lambda l:rho*a**2*mp.quad(lambda t:2*t*mp.besselk(0,l*t)*mp.besselj(0,m*t)**2,mp.linspace(0,60/l,60))-1
    return mp.sqrt(2*a*rho*(mp.sqrt(4+a*a)-2)),f
if __name__=="__main__":
    print("tau  direct E K^2   large-tau form   mean | inserted E G^2   rms")
    for t in (6,12,24,40,60):
        d,l,mn=direct(t); i=inserted(t); print(t,mp.nstr(d,7),mp.nstr(l,7),mp.nstr(mn,6),mp.nstr(mp.besselj(0,t)/2,6),"|",mp.nstr(i,7),mp.nstr(mp.sqrt(i),6))
    for m in (.5,.7,1.):
        l,f=rate(m); mp.mp.dps=15; print("m",m,"rate of E G^2",mp.nstr(l,8),"m^3/4 =",m**3/4,"pole condition by quadrature:",mp.nstr(f(l),3)); mp.mp.dps=60
    a,b=inserted(50),inserted(60); print("series: late rate with tau^-1/2 removed",mp.nstr((mp.log(b*mp.sqrt(60))-mp.log(a*mp.sqrt(50)))/10,6))
