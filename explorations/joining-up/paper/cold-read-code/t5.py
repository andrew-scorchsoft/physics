import numpy as np
from scipy.integrate import quad,solve_ivp
from scipy.optimize import brentq,linprog
hb=6.582e-16;hc=197.327e-9 # eV s, eV m
MP=1.2209e28;G=MP**-2  # eV^-2
# sum rule
g=lambda w:(1-.3j*w)**-2*np.exp(1j*w*.2)
Td=.8
print('sum rule',2/np.pi*(quad(lambda w:(1-g(w).real)/w**2,1e-6,200,limit=2000)[0]+1/200),Td)
# Prop 4
def check(g,M,al,cs=None):
    ga=np.cosh(al);v=np.tanh(al)
    f=lambda t:g(M*np.sinh(t)+0j,M*np.cosh(t)+0j).imag*(2/np.tanh(t)-np.tanh(t-al)-np.tanh(t+al))
    pts=[al]+([np.arctanh(cs)] if cs else [])
    r=quad(f,1e-9,30,points=sorted(pts),limit=4000)[0]/np.pi
    return (g(0j,M+0j)-g(1j*M*ga,1j*M*ga*v)).real,r
def Z(c):
    def z(w,k):
        s=np.sqrt(k*k-w*w/c**2+0j);
        # causal branch on real axis: Re>=0; if purely imaginary, sign -i*sgn(w)
        if abs(s.real)<1e-12*abs(s) : s=-1j*np.sign(w.real)*abs(s)
        return s
    return z
def g16(a,cs):
    z1,z2=Z(cs),Z(1.);return lambda w,k:((1+a*z1(w,k))*(1+a*z2(w,k)))**-8
gd=lambda w,k:1/(1-1j*w*.7)**2
for al in(0,.5,2,5): print('P4 (16)',al,check(g16(.3,.1),1.,al,.1),check(g16(.05,.6),1.,al,.6),'delay',check(gd,1.,al))
# braking of a uniform sphere: MC of pairwise force with displaced source
rng=np.random.default_rng(0);
def star(prof,n=6000):
    u=rng.random(n);x=rng.normal(size=(n,3));x/=np.linalg.norm(x,axis=1)[:,None]
    r=u**(1/3) if prof=='u' else np.sqrt(rng.chisquare(3,n));return x*r[:,None]
# analytic field of uniform sphere / gaussian
from scipy.special import erf
dv=np.array([1e-3,0,0]);
x=star('u',2000000);y=x+dv; r=np.linalg.norm(y,axis=1);a=-(y/np.maximum(r,1)[:,None]**3).mean(0);a0=-(x/np.maximum(np.linalg.norm(x,axis=1),1)[:,None]**3).mean(0)
print('uniform: a/(rho 4pi/3 d)',(a-a0)[0]/1e-3)
x=star('g',2000000)
m=lambda r:erf(r/2**.5)-np.sqrt(2/np.pi)*r*np.exp(-r*r/2)
fld=lambda y:-(y*(m(np.linalg.norm(y,axis=1))/np.linalg.norm(y,axis=1)**3)[:,None])
print('gauss: ratio',((fld(x+dv)-fld(x)).mean(0)[0]/1e-3)/(4*np.pi/3*(4*np.pi)**-1.5))
# orbit
be=1e-5
def rhs(t,s): 
    q,v=s[:2],s[2:];return np.r_[v,-q/np.linalg.norm(q)**3-be*v]
s=solve_ivp(rhs,(0,2000),[1.3,0,0,.7],rtol=1e-11,atol=1e-12,t_eval=[0,2000]).y
en=lambda s:.5*(s[2]**2+s[3]**2)-1/np.hypot(s[0],s[1])
print('dlnP/dt / beta',-1.5*np.log(en(s[:,1])/en(s[:,0]))/2000/be)
# double pulsar (P, Pdot values from memory)
P=8834.53;Pd=1.248e-12;rho=2.3e17;b=1.3e-4*Pd/P/3;print('Td limit',b/(4*np.pi/3*6.674e-11*rho),'rho(1.34,1.25 Msun, 14km)',[m*1.989e30/(4/3*np.pi*1.4e4**3) for m in(1.338,1.249)])
# tuned-filter tuning
tau=hb/3e4;print('tuning at top',1e-28/tau,'bottom',1e-28/(hb/1e-4))
# sky: Gruber et al. 1999 fit FROM MEMORY; keV/(cm2 s sr keV), E in keV
def I(E):
    E=np.asarray(E,float)
    return np.where(E<60,7.877*E**-.29*np.exp(-E/41.13),.0259*(E/60)**-5.5+.504*(E/60)**-1.58+.0288*(E/60)**-1.05)
cm=1/197.327e-7 # 1 cm in eV^-1
Mpc=3.0857e24
def glow_EI(w,Ec,L,R):  # w dN/dw/(dA dt dOmega) , energies eV -> keV/(cm2 s sr keV)
    sm=(hc/L)**2
    n=2*G*sm**2/(16*np.pi**3)*np.clip(Ec-w,0,None) # photons per volume time energy, natural units eV^3
    # to cm^-3 s^-1 eV^-1:  eV^3 -> n * (eV->1/cm)^3 * (eV->1/s)/eV
    n=n*(1/197.327e-7)**3*(1/hb)   
    return w*n*R*Mpc/(4*np.pi)
w=np.geomspace(1e3,1e7,3000)
def Emax(L,R): return brentq(lambda E:(glow_EI(w[w<E],E,L,R)/I(w[w<E]/1e3)).max()-1,1e4,3e7)
for L in(52e-6,40e-6):
    for R in(100,): print('L',L,'R Mpc',R,'E_c eV',Emax(L,R),'boost',Emax(L,R)/(hc/L),'Td sharp cut',2/np.pi*hb/Emax(L,R))
for L in(52e-6,40e-6):
    E=Emax(L,100);r=glow_EI(w[w<E],E,L,100)/I(w[w<E]/1e3);print('touch photon energy',L,w[r.argmax()],'E2N there keV',(glow_EI(w[w<E],E,L,100)*w[w<E]/1e3)[r.argmax()]); E=.7e6;print(' at 0.7 MeV brightness/sky',(glow_EI(w[w<E],E,L,100)/I(w[w<E]/1e3)).max())
