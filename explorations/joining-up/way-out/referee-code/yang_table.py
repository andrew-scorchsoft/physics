"""Reads table I of 1504.02545 (v2) as printed, then their equation (4.1) as printed, then the drag formula done directly (circular orbit, uniform 13 km stars).
Timing precisions typed in from the papers they cite are approximate."""
import numpy as np
G,c=6.6743e-11,299792458.;Ts=4.925491e-6;Ms=1.98841e30
R=13e3/c
sy={'J0737':(1.3381,1.2489,8834.5,.0878,1.252e-12,.014,7.9e-36,1.1e-4),'B1534':(1.3452,1.3332,36351.7,.2737,.137e-12*1.4,.05,4.3e-38,2.8e-5),'B1913':(1.4414,1.3867,27906.98,.6171,2.402e-12,.002,2.4e-39,3.6e-5),'B2127':(1.358,1.354,28968.4,.6814,3.95e-12,.03,1.6e-37,3.5e-5)}
for n,(m1,m2,P,e,pd,d,phi,f0) in sy.items():
    m1,m2=m1*Ts,m2*Ts;M=m1+m2;q=m1*m2/M**2;f=1/P;tau=phi/(2*np.pi*f0)
    v=(2*np.pi*M*f)**(1/3)
    dEfrac=lambda t:(2*np.pi)**(2/3)*np.pi*t*M/(32*q*(M*f)**3)*(m1+m2)/R**3   # their (4.1) as printed
    t41=d*2/3/dEfrac(1.)
    # correct: circular, uniform density
    Gam=(M/2)/R**3; tc=d*pd/P/3/Gam
    # self consistent peters circ
    E2=32/5*q*q*v**10; Esg=lambda p:q*M*v**p*(m1+m2)/R**3
    print(n,'table tau %.2e  their(4.1)->%.2e  correct(observed Pdot) %.2e  ratio correct/table %.1e; force*v / printed = v = %.2e; quad ratio %.0f'%(tau,t41,tc,tc/tau,v,32/5*(2*np.pi)**(10/3)/(32/np.pi)))
