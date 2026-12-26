"""Where does a canonical half-power marker cross the horizon on this branch's extrapolated geometry?"""
import csv
import numpy as np
from scipy.optimize import brentq
from model import O_R
from wave_growth import HERE, HC, hu, C_OVER_H, totals, trajectory, values

def main():
    # Formal continuation used ONLY to locate WKB breakdown; once the phase has
    # not begun oscillating, a conserved oscillation number is no longer supplied by the action.
    background=trajectory(-np.log(1e10),.01)
    def point(n):
        return values(n,background(n))
    def ah(n):
        return np.exp(n)*totals(n)[0]/C_OVER_H
    def ratio(n,m):
        v=point(n)
        return m*v['mass']/HC*C_OVER_H/v['h']
    with (HERE/'conditional-scales.csv').open() as f:
        half={float(r['m0_eV']):float(r['conditional_k_half_power_Mpcinv']) for r in csv.DictReader(f)
              if r['zi']=='99' and r['initial']=='growing' and r['thermal']=='False' and r['coupled']=='True'}
    rows=[]
    for mass in [1e-22,1e-21,1e-20,1e-19]:
        for label,k in [('Hu_canonical_half',hu(mass)),('conditional_z99_half',half[mass])]:
            ne=brentq(lambda n:ah(n)-k,-np.log(1e10),-8)
            v=point(ne)
            omega_phase=v['phase']/(3*v['h']**2)
            # Horizon entry in fully radiation-dominated expansion and constant m0,
            # independent of the extrapolated phase mass evolution.
            Hentry_rad=k*k*C_OVER_H/np.sqrt(O_R)
            pure_rad=(mass/HC)/Hentry_rad
            nonset=brentq(lambda n:ratio(n,mass)-3,-np.log(1e10),-8)
            rows.append([mass,label,k,np.exp(-ne)-1,ratio(ne,mass),pure_rad,1/ratio(ne,mass),
                         omega_phase,np.exp(-nonset)-1,ah(nonset)])
    with (HERE/'horizon-entry.csv').open('w') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow('m0_eV marker k_comoving_Mpcinv formal_entry_redshift formal_m_over_H_at_entry pure_radiation_constant_m_over_H kphysical_over_m_at_entry formal_Omegaphase_at_entry formal_z_m_equals_3H formal_aH_when_m_equals_3H_Mpcinv'.split())
        out.writerows(rows)
    print(*[r for r in rows if r[0]==1e-20],sep='\n')

if __name__=='__main__':
    main()
