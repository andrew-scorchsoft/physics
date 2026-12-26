#!/usr/bin/env python3
"""Map the published local warp envelope to a finite-redshift bound in v10 Eq. 19."""
import csv
import sys
import numpy as np
from scipy.integrate import quad, solve_ivp

from local_gravity import OMEGA_C_REFERENCE as OC, OMEGA_M_REFERENCE as OM, WARP_ENVELOPE


def excursion(z):
    ol=1-OM
    return (2/3)*np.sqrt(3*OC/OM)*(np.arcsinh(np.sqrt(OM/ol)*(1+z)**1.5)
                                    -np.arcsinh(np.sqrt(OM/ol)))


def radius(xi):
    def growth(n,x):
        return np.sqrt(3*OC*(1-1/x)/(OM+(1-OM)*np.exp(3*n)))
    result=solve_ivp(growth,(-np.log(4),0.),[xi],dense_output=True,
                     method="DOP853",rtol=2e-12,atol=1e-14)
    if not result.success:
        raise RuntimeError(result.message)
    return result.sol


def main():
    writer=csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow(("z","max_excursion_over_M","conditional_max_abs_m0_over_mz_minus1",
                     "actual_m0_over_mz_minus1_xi1p2","actual_m0_over_mz_minus1_xi1p8"))
    radii=[radius(xi) for xi in (1.2,1.8)]
    for z in (0.,0.5,1.,2.33,3.):
        low=-np.log1p(z)
        integral=quad(lambda n: np.sqrt(3*OC/(OM+(1-OM)*np.exp(3*n))),low,0.)[0]
        if abs(integral-excursion(z))>1e-12:
            raise RuntimeError("analytic integral mismatch")
        drifts=[(sol(low)[0]/sol(0.)[0]-1) for sol in radii]
        writer.writerow([f"{val:.10g}" for val in
                         (z,integral,np.sqrt(WARP_ENVELOPE/2)*integral,*drifts)])


if __name__=="__main__":
    main()
