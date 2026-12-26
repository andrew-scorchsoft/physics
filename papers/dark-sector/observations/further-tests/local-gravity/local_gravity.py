#!/usr/bin/env python3
"""Version 10 Eq. (19), screening stress test and published warp-envelope comparison.

Python 3.9+, NumPy and SciPy. Run: python local_gravity.py > local_gravity.csv
M=Mpl(reduced); x=chi/M, H0=70 km/s/Mpc. The radial potential is continued
quadratically in a neighbourhood of today's one-sided terminal field value.
"""
import csv
import sys
import numpy as np
from scipy.integrate import simpson, solve_bvp, solve_ivp


L_H = 299792.458 / 70.0  # c/H0, Mpc
OMEGA_C_REFERENCE = 0.25
OMEGA_M_REFERENCE = 0.30
ENV_RADIUS = 0.20        # Mpc
ENV_EXCESS = 200.0       # excess in critical density units if evaluated at background x
WARP_ENVELOPE = 0.0017   # Desmond & Ferreira, arXiv:2610.24618, Table I(a), >=8 Mpc


def designer(xi):
    """Rebuild Eq. (19); differentiate U_chi=chi_ddot along positive-speed branch."""
    def e2(n):
        return OMEGA_M_REFERENCE*np.exp(-3*n)+1-OMEGA_M_REFERENCE

    def g(n, x):
        return np.sqrt(3*OMEGA_C_REFERENCE*np.exp(-3*n)*(1-1/x)/e2(n))

    res=solve_ivp(g,(np.log(.25),0.),[xi],rtol=1e-12,atol=1e-14,
                  dense_output=True,method="DOP853")
    if not res.success:
        raise RuntimeError(res.message)
    def acceleration(n):
        x=float(res.sol(n)[0]); speed=float(g(n,x))
        phase=OMEGA_C_REFERENCE*np.exp(-3*n)/x
        return (3*phase/x-3*e2(n)*speed)/2  # U_x/(H0^2 M^2)
    x=float(res.y[0,-1]); speed=float(g(0,x))
    h=-1.5*OMEGA_M_REFERENCE; om=OMEGA_C_REFERENCE/x
    t=3*om/x
    g_n=acceleration(0)-h*speed
    t_n=t*(-3-2*h-2*speed/x)
    uxx=(2*h*acceleration(0)+(t_n-3*g_n)/2)/speed
    # Independent one-sided derivative, using only the reconstructed field interval.
    step=1e-5
    uxx_fd=(3*acceleration(0)-4*acceleration(-step)+acceleration(-2*step))/(2*step*speed)
    if abs(uxx-uxx_fd)>1e-7:
        raise RuntimeError("potential curvature cross-check failed")
    return x,speed,om,uxx


def halo(x0, om, uxx, radius, excess):
    """Solve a spherical field boundary-value problem outside equilibrium (fixed phase number).

    Delta x=ampl*y, radial coordinate s=r/R. Match to a decaying *linear*
    exterior at R. In the constant-density interior the inverse-mass
    source retains its full dependence on the field. Y=y(0), y'(0)=0.
    """
    k2=(radius/L_H)**2
    ampl=k2*excess/x0
    kbg=np.sqrt(k2*(uxx+6*om/x0**2))
    def rhs(s, state):
        y,dy=state
        t=ampl*y/x0
        source=3*((om/excess)*(2*t+t*t)-1)/(1+t)**2
        return np.array([dy, k2*uxx*y+source])
    def bc(left,right):
        return np.array([left[1],right[1]+(1+kbg)*right[0]])
    # The 2 y'/s term is supplied by solve_bvp's regular-singular option.
    grid=np.linspace(0,1,81)
    seed=np.array([1.5-.5*grid**2,-grid])
    bvp=solve_bvp(rhs,bc,grid,seed,S=np.array([[0.,0.],[0.,-2.]]),
                  tol=2e-10,max_nodes=2000)
    if not bvp.success:
        raise RuntimeError(bvp.message)
    s=np.linspace(0,1,1001); y,dy=bvp.sol(s); t=ampl*y/x0
    if max(abs(t))>=1e-4:
        raise RuntimeError("exterior linearisation requires rechecking")
    mass=simpson(3*s*s*((1+om/excess)/(1+t)-om/excess),x=s)
    scalar_ratio=2*abs(dy[-1])/(x0**2*(1+t[-1])*mass)
    m_env2=uxx+6*(om+excess)/(x0**2*(1+t[0])**3)
    return float(t[0]), scalar_ratio, L_H/np.sqrt(m_env2)


def main():
    names=("x_initial","x_today","Omega_phase_today","dlnm_dN_today","Uxx_over_H02",
           "Meff2_over_H02","range_background_Mpc","pair_strength","warp_envelope_ratio",
           "max_external_response_fraction","max_equal_source_test_fraction",
           "top_hat_center_dx_over_x","top_hat_surface_force_ratio",
           "range_halo_center_Mpc","range_at_0p4_GeV_cm3_Mpc")
    writer=csv.writer(sys.stdout,lineterminator="\n"); writer.writerow(names)
    for xi in (1.2,1.8):
        x,speed,om,uxx=designer(xi)
        mu2=uxx+6*om/x**2
        eta=2/x**2
        delta, ratio, halo_range=halo(x,om,uxx,ENV_RADIUS,ENV_EXCESS)
        # Local curvature diagnostic at background x in uniform 0.4 GeV/cm^3.
        # Rho_crit=3H0^2/(8 pi G), converted to GeV/cm^3.
        rho_crit=3*(70000/3.085677581491367e22)**2/(8*np.pi*6.67430e-11)
        rho_crit_GeV=rho_crit/(1.78266192162790e-27*1e6)
        high_range=L_H/np.sqrt(uxx+6*(0.4/rho_crit_GeV)/x**2)
        if abs(ratio/eta-1)>2e-5:
            raise RuntimeError("unscreened spherical limit failed")
        values=(xi,x,om,-speed/x,uxx,mu2,L_H/np.sqrt(mu2),eta,eta/WARP_ENVELOPE,
                WARP_ENVELOPE/eta,np.sqrt(WARP_ENVELOPE/eta),
                delta,ratio,halo_range,high_range)
        writer.writerow([f"{z:.10g}" for z in values])


if __name__=="__main__":
    main()
