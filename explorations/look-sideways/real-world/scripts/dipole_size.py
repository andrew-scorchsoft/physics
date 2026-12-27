# Size of a false dipole from a relative redshift offset, using the formula in arXiv 2612.09545 (systematics section)
import numpy as np
from scipy.integrate import simpson
h,Om,Ob,ns,s8=.6736,.3153,.0493,.965,.81
def T(k): # Eisenstein-Hu 1998 no-wiggle
    om,ob=Om*h*h,Ob*h*h;th=2.7255/2.7
    s=44.5*np.log(9.83/om)/np.sqrt(1+10*ob**.75); a=1-.328*np.log(431*om)*ob/om+.38*np.log(22.3*om)*(ob/om)**2
    G=Om*h*(a+(1-a)/(1+(.43*k*h*s)**4)); q=k*th*th/G
    L=np.log(2*np.e+1.8*q);C=14.2+731/(1+62.5*q); return L/(L+C*q*q)
k=np.logspace(-4,1.5,20000);P=k**ns*T(k)**2
W=lambda x:3*(np.sin(x)-x*np.cos(x))/x**3
P*=s8**2/simpson(P*k**3*W(8*k)**2/(2*np.pi**2),x=np.log(k)); P*=np.exp(-(k*.5)**2)
j0=lambda x:np.sin(x)/x
j1=lambda x:np.sin(x)/x**2-np.cos(x)/x
j2=lambda x:(3/x**2-1)*np.sin(x)/x-3*np.cos(x)/x**2
xi=lambda d,j:np.array([simpson(P*k**3*j(k*x)/(2*np.pi**2),x=np.log(k)) for x in d])
z=.2;E=np.sqrt(Om*(1+z)**3+1-Om);H=100*E/(1+z);Omz=Om*(1+z)**3/E**2;f=Omz**.55
zz=np.linspace(0,z,500); chi=simpson(2997.92458/np.sqrt(Om*(1+zz)**3+1-Om),x=zz)
a=np.linspace(1e-4,1/(1+z),4000);g=lambda A:np.sqrt(Om/A**3+1-Om)*simpson((np.linspace(1e-4,A,4000)*np.sqrt(Om/np.linspace(1e-4,A,4000)**3+1-Om))**-3,x=np.linspace(1e-4,A,4000))
D=g(1/(1+z))/g(1.)
d=np.arange(5,121,1.);print('z',z,'f',f,'D',D,'chi',chi,'xi_m(10),(40) today',xi([10.,40.],j0))
bB,bF=1.5,1.15   # assumed
x0=D**2*(bB*bF+f*(bB+bF)/3+f*f/5)*xi(d,j0); x2=-D**2*(2*f*(bB+bF)/3+4*f*f/7)*xi(d,j2)
Hc=H/299792.458  # h/Mpc
I1=np.array([simpson(P*k**2*j1(k*x)/(2*np.pi**2),x=np.log(k)) for x in d])
Hd=1-1.5*Omz  # Hdot/calH^2 (conformal)
def q(s,e):return (5*s-2)/(chi*Hc)-5*s-Hd+e
for sB,sF in ((1.5,.4),(1.0,.4)):
    C=bF*q(sB,0)-bB*q(sF,0)+.6*f*(q(sB,0)-q(sF,0)); rel=Hc*f*D*D*I1*C
    per=-(1/H)*(np.gradient(x0,d)+.4*np.gradient(x2,d)+6*x2/(5*d))  # per +1 km/s (faint minus bright)
    for lo,hi in ((30,120),(10,30),(5,20)):
        m=(d>=lo)&(d<=hi); w=rel[m]*d[m]**2; print('s',sB,sF,'range',lo,hi,'dA per km/s %.4f'%((w*per[m]).sum()/(w*rel[m]).sum()),'rel(40) %.2e'%rel[35])
# gravitational-redshift only part: potential term Hc-order: use C_grav = (bB-bF) in units of matter: psi' term
gr=1.5*Omz*Hc*D*D*I1*(bB-bF)
for lo,hi in ((30,120),(10,30)):
    m=(d>=lo)&(d<=hi); w=gr[m]*d[m]**2; print('fraction of pure gravitational term per km/s',lo,hi,'%.2f'%((w*per[m]).sum()/(w*gr[m]).sum()))
