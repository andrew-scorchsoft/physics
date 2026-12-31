# <w a a wbar> disk, order w(0) a^mu(x) a^nu(1) wbar(inf); analytic integrand from <GG...>; small s,t
from mpmath import *
mp.dps=30
def A(s,t):
    d=(1+s)/4*(beta(-1-s,mpf(1)/2-t)+beta(-1-s,mpf(3)/2-t))      # delta^{mu nu} part
    m=-(s/4)*beta(-s,mpf(1)/2-t)                                # i * M^{mu nu} part (generator on dotted spinor)
    return d,m
for e in ('1e-2','1e-3','1e-4'):
    s,t=-mpf(e),-mpf(e)*1.7;u=-s-t; d,m=A(s,t)
    print(e,'delta part minus gauge exchange -(t-u)/4s:',nstr(d+(t-u)/(4*s),6),'  i*Mmunu contact:',nstr(m,8))
print('w^4 disk in same normalisation: contact -(2P-Q)/4. Contact magnitudes 1/4 each => D-term (g^2/2)Tr(W^c + kappa*(i/2) E^c[phi,phi])^2 with |kappa|=1; no a_mu a_mu wbar w contact')
