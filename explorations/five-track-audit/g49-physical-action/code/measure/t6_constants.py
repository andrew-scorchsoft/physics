"""Exact bookkeeping of the k-instanton measure from the annulus, generator by generator, compared with SWY."""
from sympy import *
tau,al,V,Zk=symbols('tau alpha V Z',positive=True)
def derived(k,verbose=False):
    k=Integer(k);C=pi**3*tau
    f={}
    f['annulus  2^{-8k^2}C^{-4k^2}(2pi)^{-5k^2}']=2**(-8*k**2)*C**(-4*k**2)*(2*pi)**(-5*k**2)
    f['ghost -> C^{k^2} * (xi^1 gaussian 2 sqrt(pi/C))^{k^2}']=(C*2*sqrt(pi/C))**(k**2)
    f['1/int dvartheta, modulus: 1/(4^{k^2} 2pi sqrt k V)']=1/(4**(k**2)*2*pi*sqrt(k)*V)
    f['stretched 2^{-6k}pi^{-2k}']=2**(-6*k)*pi**(-2*k)
    f['chi: Xt=2 sqrt2 chi (6k^2)']=(2*sqrt(2))**(6*k**2)
    f['rel. a: Xt=sqrt(2/C) a (4(k^2-1))']=sqrt(2/C)**(4*(k**2-1))
    f['rel. theta: tht=C^{-1/2} th (8(k^2-1)), Berezin']=sqrt(C)**(8*(k**2-1))
    f['CM x: Xt^0=sqrt k (1/pi)sqrt(2/al) x_CM (4)']=(sqrt(k)*sqrt(2/al)/pi)**4
    f['CM theta: tht^0=sqrt k th_CM/(2 pi i) (8), Berezin']=(sqrt(k)/(2*pi*I))**(-8)
    r=1
    for n,v in f.items():
        r*=v
        if verbose: print('  ',n,'=',powsimp(simplify(v)))
    return simplify(r)
def swy(k):
    k=Integer(k)
    return k**Rational(-7,2)*2**(-3*k**2-6*k+7)*pi**(-9*k**2-2*k-3)*tau**(-Rational(3,2)*k**2-2)*al**-2/V
derived(2,True)
for k in range(1,7): print('k=',k,' derived/SWY measure =',simplify(derived(k)/swy(k)))
def B(k): return 2**(3*k**2+6*k-3)*pi**(Rational(9,2)*k**2+2*k-1)*(pi**3*tau)**(Rational(3,2)*k**2)
ins=lambda k: k**2     # <prod_4 Tr W^c>/<1>, from the (assumed) FI-independence gaussian; k=1 is exact
for k in range(1,7):
    # amplitude ratio with Z_1=B(1)
    R=simplify(derived(k)*ins(Integer(k))*Zk/(derived(1).subs(V,1)*B(1)))
    print('k=',k,' A_k/A_1 / [ Z_k/(B_k V_k) ] =',simplify(R/(Zk/(B(Integer(k))*V))))
print('Z_1 direct: 4 pi^5 int W^2 exp(-W^2/16C) =',simplify(4*pi**5*integrate(Symbol('W')**2*exp(-Symbol('W')**2/(16*pi**3*tau)),(Symbol('W'),0,oo))/B(Integer(1))),'* B_1')
# Berezin reorderings
par=lambda n,m:(n*(n-1)//2)*(m*(m-1)//2)%2
print('grid transposition signs (n spinor comps, k^2 or k copies): ',[(n,k,par(n,k)) for n in(8,16,4) for k in(1,2,3,4,9,16) if par(n,k)])
print('mu,mubar d^{4k}mu d^{4k}mubar -> prod pairs parity:',[(4*k)*(4*k-1)//2%2 for k in range(1,9)])
print('ghost d^{k2}xi1 d^{k2}xi2 -> prod pairs parity:',[(k*k)*(k*k-1)//2%2 for k in range(1,12)])
# deformed partition function: Full_k = coeff of q^k in prod(1-q^n)^(-a), a=(e1-m)(e2-m)/(e1 e2)
a,q=symbols('a q');K=6
ser=series(exp(a*sum(q**k*divisor_sigma(k)/k for k in range(1,K+1))),q,0,K+1).removeO()
prodser=series(prod([series((1-q**n)**(-a),q,0,K+1).removeO() for n in range(1,K+1)]),q,0,K+1).removeO()
print('product = exp(a sum sigma_{-1} q^k):',expand(ser-prodser)==0)
for k in range(1,K+1):
    z=factor(expand(ser).coeff(q,k)/a)
    print('k=',k,' centred deformed z_k(a)=',z,'; a=1 (m->0):',z.subs(a,1),'; a=0 (m=eps_1):',z.subs(a,0),'; p(k)=',partition(k),' sigma_{-1}=',Rational(divisor_sigma(k),k))
