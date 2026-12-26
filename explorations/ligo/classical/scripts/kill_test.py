"""Kill test for T05-16. How much gravitational-wave energy does the noise make
by nucleosynthesis, by recombination and by today, against the radiation limit?"""
import csv, os, sys
import numpy as np
from cosmo import *

def run(write=True):
    rows = []
    for cut in ("physical", "comoving"):
        a, r = history(cut)
        t = cumtrap(1 / E(a), np.log(a)) / H0 + a[0]**2 / (2*np.sqrt(OR)) / H0
        for ell in (1e-3, 100.0):
            q = q_of(D_FLOOR_QUOTED, ell)
            for name, tt in (("1 s", 1.0), ("nucleosynthesis, 200 s", 200.0),
                             ("recombination, a=1/1090", None), ("today", -1)):
                aa = 1/1090 if tt is None else (1.0 if tt == -1 else np.interp(tt, t, a))
                rho = q * np.exp(np.interp(np.log(aa), np.log(a), np.log(r)))
                # one neutrino species has density ONU1/a^4 (after e+e- annihilation)
                rows.append(dict(cutoff=cut, ell_m=ell, epoch=name, a="%.3e" % aa,
                    rho_over_total="%.2e" % (rho / E(aa)**2),
                    dNeff="%.2e" % (rho * aa**4 / ONU1)))
    if write:
        with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../kill_test.csv"), "w") as f:
            w = csv.DictWriter(f, rows[0]); w.writeheader(); w.writerows(rows)
    return rows

if __name__ == "__main__":
    for r in run(): print(r)
