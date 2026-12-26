"""Time delays of waves on a scalar-Gauss-Bonnet black hole.

Potentials: Nie et al., arXiv:2410.10973v4, Appendix A (their action, eq. ESGBAction).
Units r_g = 2GM = 1, x = r/r_g, J = l(l+1). alpha = (GM Lambda)^-2.
Phase convention: time delay = d(2 delta)/d omega at fixed l.
"""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad

A0 = lambda x: 1 - 1/x
A1 = lambda x: (10*x**4+130*x**3+33*x**2+24*x-50)/(240*x**7)
B1 = lambda x: (60*x**5+30*x**4+260*x**3+15*x**2+12*x-230)/(240*x**7)

def V0(x, J): return A0(x)*(J/x**2+1/x**3)                       # scalar, GR
def Vm(x, J): return A0(x)*(J/x**2-3/x**3)                       # odd, GR
def Vp(x, J):                                                    # even, GR
    y=(J-2)*x
    return A0(x)/(x**3*(y+3)**2)*((J-2)**2*J*x**3+3*(J-2)**2*x**2+9*y+9)

def P(x, J): return 2*(J-2)*x**4+3*x**3+3*(J-2)**2*x**2+13*(J-2)*x+15
def V12(x, J): return A0(x)*P(x,J)/(x**5*((J-2)*x+3)**2)

def dV0_paper(x, J, w, two=False):
    """delta V_1^(0) as printed. two=True replaces [(J-2)x+3] by [2(J-2)x+3]."""
    D = (2 if two else 1)*(J-2)*x+3
    a = A0(x)*(x+2)/((J+1)*x**6*D)*P(x,J)*w**2
    b = (120*(J*J-5*J+6)*x**8+20*(37*J**3-142*J**2+148*J-33)*x**7
         -10*(82*J**3-413*J**2+1064*J-1177)*x**6
         +6*(180*J**4-1069*J**3+1939*J**2+1248*J-6170)*x**5
         +(-1080*J**4+16608*J**3-72417*J**2+80496*J+34521)*x**4
         -4*(2455*J**3-28001*J**2+61403*J-13711)*x**3
         -2*(26095*J**2-129754*J+92191)*x**2-180*(520*J-987)*x-57600)
    return a+b/(240*(J+1)*x**11*D)

def dVm(x, J, w):
    """Odd correction as printed (the label in the paper reads V^-)."""
    return A0(x)*(2*x*x+3*x+4)*w**2/x**5+(2880*x**6-160*(71*J-567)*x**5+160*(73*J-774)*x**4
        +48*(11*J+745)*x**3+384*(61*J-1472)*x**2-32*(685*J-32631)*x-491520)/(3840*x**10)

def xmax(V, J):
    from scipy.optimize import minimize_scalar
    r=minimize_scalar(lambda x:-V(x,J)/J,bounds=(1.05,4),method='bounded',options=dict(xatol=1e-12))
    return r.x, V(r.x,J)

def turning(V, J, w):
    xm,_=xmax(V,J)
    return brentq(lambda x: w*w-V(x,J), xm, 1e7, xtol=1e-14, rtol=1e-14)

def dphase(V, dV, J, w, metric=False):
    """first-order change of 2*delta: -int dV/sqrt(w^2-V) dr* + 2 int sqrt(w^2-V) d(1/sqrt(AB)) dr"""
    xt=turning(V,J,w)
    def f(t):
        x=xt+t*t
        q=np.sqrt(max(w*w-V(x,J),1e-300))
        v=-dV(x,J,w)/q/A0(x)
        if metric: v+=2*q*(-(A1(x)+B1(x))/2/A0(x)**2)
        return 2*t*v
    a=quad(f,0,1,limit=400,epsrel=1e-10)[0]
    g=lambda s: f(s/(1-s))/(1-s)**2
    return a+quad(g,0.5,1-1e-9,limit=400,epsrel=1e-10)[0]

def delay(V, dV, l, gamma, metric=False, h=1e-4):
    """returns (omega r_g, omega * dT) per unit coupling^2 (or per unit coupling)"""
    J=l*(l+1.0); w=np.sqrt(gamma*xmax(V,J)[1])
    p=[dphase(V,dV,J,w*(1+k*h),metric) for k in (-2,-1,1,2)]
    d=(p[0]-8*p[1]+8*p[2]-p[3])/(12*h)      # = omega d/d omega
    return w, d

def mix_eik(x, J, w=0): return 3*A0(x)*J/x**5   # |off-diagonal potential| / alpha, large l
