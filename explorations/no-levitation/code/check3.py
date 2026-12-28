from sympy import *
# Sharpness: Lam=0 Weyl coords. Lap3 psi = e^{-2psi}|dphi|^2 ; div(e^{-2psi} dphi)=0 (flat 3d). psi=lnN.
# Build regular axisymmetric power series from axis data so that U=m N - q phi has an isolated strict minimum, |q|<m.
r,z=symbols('r z'); m,q=Integer(2),Integer(1); a=Rational(1,3); K=4
# U along the axis chosen; N on axis free analytic: ln N = a z + s z^2 ; phi on axis from U
s=Integer(0)
def build(s):
    psi0=a*z+s*z**2; w=Rational(1,9)
    Uax=m+w*z**2                       # U on axis = m + w z^2
    ph0=(m*sum(psi0**n/factorial(n) for n in range(K+1))-Uax)/q
    return psi0,trunc(ph0),w

def trunc(e): 
    p=Poly(expand(e),r,z); return sum(c*r**i*z**j for (i,j),c in p.terms() if i+j<=K)
def eexp(p): # e^{-2p} series
    return trunc(sum((-2*p)**n/factorial(n) for n in range(K+1)))
psi0,ph0,w=build(s); psi,ph=psi0,ph0
for it in range(1,K//2+1):
    lap=lambda f:diff(f,r,2)+expand(diff(f,r)/r)+diff(f,z,2)
    E1=trunc(eexp(psi)*(diff(ph,r)**2+diff(ph,z)**2)-lap(psi)); E2=trunc(2*(diff(ph,r)*diff(psi,r)+diff(ph,z)*diff(psi,z))-lap(ph))
    k=2*it
    c1=Poly(E1,r).coeff_monomial(r**(k-2)); c2=Poly(E2,r).coeff_monomial(r**(k-2))
    psi=expand(psi+c1*r**k/k**2); ph=expand(ph+c2*r**k/k**2)
U=trunc(m*sum(psi**n/factorial(n) for n in range(K+1))-q*ph)
P=Poly(U,r,z)
print('U: const',P.coeff_monomial(1),' z:',P.coeff_monomial(z),' z^2:',factor(P.coeff_monomial(z**2)),' r^2:',factor(P.coeff_monomial(r**2)))
tr=factor(2*P.coeff_monomial(z**2)+4*P.coeff_monomial(r**2)); print('trace/m',tr/m,' predicted (m2/q2-1)a^2 =',(m**2/q**2-1)*a**2)
# check residual orders
lap=lambda f:diff(f,r,2)+expand(diff(f,r)/r)+diff(f,z,2)
E1=expand(trunc(eexp(psi)*(diff(ph,r)**2+diff(ph,z)**2)-lap(psi))); E2=expand(trunc(2*(diff(ph,r)*diff(psi,r)+diff(ph,z)*diff(psi,z))-lap(ph)))
low=lambda E:[ (i,j) for (i,j),c in Poly(E,r,z).terms() if i+j<=K-2 and simplify(c)!=0]
print('residual terms up to order K-2:',low(E1),low(E2))
# D. dimension D and dilaton with minimal checks: Gibbons-Maeda-type, D=4, L=R-2(dphi)^2-e^{-2al phi}F^2, mass m e^{al phi}
R=symbols('R',positive=True)
def dil(al2,rp,rm,mm,qq,R0):
    al=sqrt(al2); lam=(1-rp/R)*(1-rm/R)**((1-al2)/(1+al2)); C2=R**2*(1-rm/R)**(2*al2/(1+al2))
    e2=(1-rm/R)**(2*al2/(1+al2))            # e^{2 al phi} up to sign convention
    Q=sqrt(rp*rm/(1+al2)); 
    lapf=lambda f: sqrt(lam)/C2*diff(C2*sqrt(lam)*diff(f,R),R)
    N=sqrt(lam)
    out=[]
    for sg in (1,-1):
        E=e2**sg                              # e^{2 al phi}
        phip=E*Q/C2                           # Gauss: e^{-2al phi} C2 phi'/N *sqrt(lam)=Q -> phi'=E Q/C2
        W=N*sqrt(E); dil_ok=N_((lapf(log(E)/2)+lam*diff(log(N),R)*diff(log(E)/2,R)-al2*phip**2/E/lam*lam).subs(R,R0))
        N_ok=N_((lapf(N)-phip**2*lam/(N*E)).subs(R,R0))
        if abs(dil_ok)+abs(N_ok)>1e-12: continue
        LU=mm*lapf(W)-qq*sqrt(lam)/C2*diff(C2*sqrt(lam)*phip,R); dU=mm*diff(W,R)-qq*phip
        ph_=log(E)/2
        # identity: LapU - al dphi.dU = m(1+al2)|dphi_e|^2/W - q dphi_e.dlnW
        resid=LU-lam*diff(ph_,R)*dU-(mm*(1+al2)*lam*phip**2/W-qq*lam*phip*diff(log(W),R))
        out.append((sg,N_(resid.subs(R,R0)).n(3)))
    return out
N_=lambda e:e.evalf(30)
print('dilaton residuals',dil(Rational(1,3),Integer(2),Rational(1,2),1,3,Integer(5)),dil(Integer(3),Integer(2),Rational(1,2),2,1,Integer(5)))
# D=5,6 RN-dS
for D in (5,6):
    M,Q2,L=Rational(1),Rational(1,3),Rational(1,20); n=D-3
    f=1-2*M/R**n+Q2/R**(2*n)-2*L*R**2/((D-1)*(D-2)); ph=sqrt(Q2)/R**n     # normalised: extremal N=1-ph
    lapf=lambda g: sqrt(f)/R**(D-2)*diff(R**(D-2)*sqrt(f)*diff(g,R),R)
    N=sqrt(f); mm,qq=2,3; U=mm*N+qq*ph; x=Rational(mm**2,qq**2)
    rhs=f*((1-2*x)*diff(N,R)*diff(U,R)+Rational(mm)/qq**2*diff(U,R)**2)/N-mm*2*L/(D-2)*N-mm/N*(1-x)*f*diff(N,R)**2
    print('D',D,'residual',N_((lapf(U)-rhs).subs(R,Rational(17,10))).n(3))
