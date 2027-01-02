"""D501 exact geometry and theta2 actual local-X0 contour, relative free kernel only."""
import mpmath as mp
mp.mp.dps=60

def geom(A,B,y,Q):
    Ai=A/y; Bi=-B
    a=1+Bi*B*Q; b=Bi*Q*A; c=Ai*Q*B; d=Ai*Q*A
    tr=a+d; det=A*Ai*Q
    disc=mp.sqrt((d-a)**2+4*b*c)
    # stable small root using product and large root
    ro=(a-d+disc)/(2*c)
    ri=y/ro
    assert ro<ri<0
    lam=2*det/(tr+mp.sqrt(tr*tr-4*det))**2*2 # 4 det/(tr+sqrt)^2
    K=(1-ri)/(1-ro)
    om=lambda z: K*(z-ro)/(z-ri)
    eta=om(y); Kb=om(Bi/Ai)
    omw=lambda w:K*(1-(Bi-Ai*ro)*w)/(1-(Bi-Ai*ri)*w)
    assert abs(ri*ro-y)<mp.mpf('1e-55')
    assert abs(K*Kb-lam*eta)<mp.mpf('1e-55')
    assert abs(om((a*1+b)/(c*1+d))-lam*om(1))<mp.mpf('1e-50')
    return lam,K,eta,Kb,omw,Ai

def funcs(lam,eta):
    nome=mp.sqrt(lam)
    zz=mp.log(eta)/(2j*mp.pi)
    th=lambda n,z:mp.jtheta(n,mp.pi*z,nome)
    E=lambda z: th(1,z)/(mp.pi*mp.jtheta(1,0,nome,1))
    P=lambda z:mp.pi*mp.jtheta(1,mp.pi*z,nome,1)/th(1,z)
    rat=th(2,0)/th(2,zz)
    F=lambda s:E(s-zz)/(E(s)*E(zz))*th(2,s)/th(2,s-zz)
    return zz,P,rat,F

def calc(A,B,y,Q,check_contour=True):
    lam,K,eta,Kb,omw,Ai=geom(A,B,y,Q)
    zz,P,rat,F=funcs(lam,eta)
    v=mp.mpf('.5')
    # Exact maximum/minimum of |Mobius| on circle (real coefficients).
    m0=abs(omw(v));m1=abs(omw(-v))
    assert lam<min(m0,m1)<=max(m0,m1)<eta
    # zero inside and reciprocal pole outside are checked by K relation
    for ang in (mp.mpf('.2'),mp.mpf('1.2'),mp.mpf('2.4')):
        om=omw(v*mp.exp(1j*ang))
        s=mp.log(om)/(2j*mp.pi)
        assert abs(F(s)-rat*(P(s-zz-mp.mpf('.5'))-P(s)+P(zz)))<mp.mpf('1e-50')
    correction=4j*mp.pi*rat*mp.nsum(lambda j:(1-eta**(-2*j))*K**(2*j)/(1-lam**(2*j)),[1,mp.inf])
    exact=rat*P(zz)+correction
    if check_contour:
        # true local angular measure dw/w, not uniform ds
        avg=mp.quad(lambda ang:F(mp.log(omw(v*mp.exp(1j*ang)))/(2j*mp.pi)),[0,mp.pi,2*mp.pi])/(2*mp.pi)
        assert abs(avg-exact)<mp.mpf('1e-45'),(avg,exact)
    coef=4j*mp.pi*(2*mp.sqrt(y)/(1+y))*(1-y*y)*Ai*Ai*B*B
    return correction,coef

for A,B,y in [(mp.mpf('.3'),mp.mpf('-.14'),mp.mpf('1.4')),
              (mp.mpf('.22'),mp.mpf('-.1'),mp.mpf('2.1')),
              (mp.mpf('.34'),mp.mpf('-.18'),mp.mpf('4.5'))]:
    corr,coef=calc(A,B,y,mp.mpf('.01'))
    assert abs(corr)>0
    small,coef=calc(A,B,y,mp.mpf('1e-6'),False)
    assert abs(small/(mp.mpf('1e-6')**2*coef)-1)<mp.mpf('1e-5')
    print('A B y',A,B,y,'true contour Q² coefficient',mp.nstr(coef,18),'ratio',mp.nstr(small/(mp.mpf('1e-6')**2*coef),18))
print('PASS exact Schottky inversion, theta2 elliptic identity, true contour mean and nonzero Q² asymptotic')
