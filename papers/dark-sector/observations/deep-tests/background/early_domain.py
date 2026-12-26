#!/usr/bin/env python3
"""Domain of the analytic matched background and the averaged light angular field."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.constants import parsec, physical_constants
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

OUT = Path(__file__).resolve().parent
OB, OP, F0, OR, X0 = .049, .265, .999, .000092, 64.
OC, B = OP/F0, F0*X0
OM, OL = OB+OC, 1-OB-OC-OR
C_H = 299792.458/67.4
H0EV = 67.4*1000/(1e6*parsec)*physical_constants['reduced Planck constant in eV s'][0]
M0_EV = 1e-20
MASS = M0_EV/H0EV
S0 = np.sqrt((1-F0)/F0)

def G(s):
    return np.arcsinh(s)+s*np.sqrt(1+s*s)

def kernel(u):
    return 2*np.sqrt(3*OC)/(B*np.sqrt(OR+OM*u*u+OL*u**8))

G_INF = G(S0)+quad(kernel,0,1,epsabs=1e-14)[0]
S_INF = brentq(lambda s:G(s)-G_INF,0,1,xtol=1e-15)
X_INF = B*(1+S_INF**2)
DEFICIT = S_INF**2/(1+S_INF**2)
A = np.sqrt(12*OC*DEFICIT/OR)
KAPPA = 1.5*OC*DEFICIT*A**6

def state(a):
    u = np.sqrt(a)
    goal = G_INF-quad(kernel,0,u,epsabs=1e-14)[0]
    s = brentq(lambda s:G(s)-goal,0,1,xtol=1e-15)
    e = np.sqrt(OR/a**4+OM/a**3+OL)
    x = B*(1+s*s)
    f = 1/(1+s*s)
    p = -np.sqrt(3*OC/a**3)*s/np.sqrt(1+s*s)
    phase = 3*OC/a**3*f
    ux = (phase/x-3*e*p)/2
    hdot = -1.5*OM/a**3-2*OR/a**4
    uxx = (phase/x*(-3*e-2*p/x)-3*hdot*p-3*e*ux)/(2*p)
    m = MASS*X0/x
    return dict(a=a,z=1/a-1,x=x,xN=p/e,E=e,F=f,U=3*OL+p*p/2,Ux=ux,
                xNN=(ux/e**2)-(p/e)*hdot/e**2,mr2H2=(uxx+2*phase/x**2)/e**2,
                mH=m/e,kh=a*e/C_H,kw=a*np.sqrt(2*m*e)/C_H,g=-p/(x*e))

def root(fn,lo=1e-12,hi=1):
    return np.exp(brentq(lambda n:fn(state(np.exp(n))),np.log(lo),np.log(hi),xtol=1e-13))

def main():
    a100=root(lambda s:s['mH']-100)
    meta=dict(H0_eV=H0EV,m0_eV=M0_EV,Omega_m_ref=OM,Omega_L=OL,b=B,
              s_infinity=S_INF,x_infinity=X_INF,F_infinity=1-DEFICIT,
              A=A,kappa=KAPPA,m_infinity_over_m0=X0/X_INF,
              z_for_mH={k:1/root(lambda s:s['mH']-float(k))-1 for k in ['1','3','10','100','1000']},
              kmax_Mpc_for_mH100_k_over_aH_point1=.1*state(a100)['kh'],
              kw_rad_asymptote_Mpc=np.sqrt(2*(MASS*X0/X_INF)*np.sqrt(OR))/C_H)
    modes=[]
    for k in [.001,.01,.05,.1,.18,.2,.25,.3,.5,1]:
        entry=root(lambda s:k/s['kh']-1,hi=.2)
        last_init=root(lambda s:k/s['kh']-.1,hi=.1)
        h=state(entry)
        modes.append(dict(k_Mpc=k,horizon_enter_z=1/entry-1,mH_at_entry=h['mH'],
              wave_pressure_over_H2_at_entry=(k/h['kw'])**4,
              min_z_superhorizon_margin=1/last_init-1,max_z_wkb_margin=1/a100-1,
              both_margins_overlap=last_init>=a100))
    epochs=[]
    for z in [1e9,1e8,1e7,3e6,2e6,1e6,1e5,1e4,3400,1089,50,3,0]:
        s=state(1/(1+z)); epochs.append(s)
    for fname, table in [('mode-domain.csv',modes),('background-grid.csv',epochs)]:
        with (OUT/fname).open('w') as f:
            wr=csv.DictWriter(f,fieldnames=table[0],lineterminator='\n');wr.writeheader();wr.writerows(table)
    check=solve_ivp(lambda n,s:-np.sqrt(3*OC*np.exp(n))/(2*B*np.sqrt(OR+OM*np.exp(n)+OL*np.exp(4*n))*np.sqrt(1+s*s)),
                  (0,-30),[S0],rtol=2e-13,atol=2e-15,method='DOP853',dense_output=True)
    aa=np.geomspace(1e-12,1,50)
    meta['independent_implicit_minus_ODE_largest_x_M']=max(abs(B*(1+check.sol(np.log(a))[0]**2)-state(a)['x']) for a in aa)
    s=state(1e-12)
    meta['checks_at_a_1em12']=dict(psi_over_Aroota=(X_INF-s['x'])/(A*1e-6),
         scaled_potential_over_kappa=s['U']*(X_INF-s['x'])**6/KAPPA,mr2_over_H2=s['mr2H2'])
    assert meta['independent_implicit_minus_ODE_largest_x_M']<1e-11
    assert abs(s['mr2H2']-5.25)<.01
    (OUT/'domain-summary.json').write_text(json.dumps(meta,indent=2)+'\n')
    print(json.dumps(meta,indent=2))
    print(modes[-5:])

if __name__=='__main__':main()
