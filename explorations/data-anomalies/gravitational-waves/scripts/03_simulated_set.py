"""Reduce the collaboration's simulated signals to those the searches found (false alarm
rate below one a year), and store what the tests need.  Usage: python -I 03_... DATA_DIR"""
import sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import run_of
D = sys.argv[1]
a = np.load(D + '/injections.npz')
far = np.full(len(a['weights']), np.inf)
for k in a.files:
    if k.endswith('_far'):
        far = np.fmin(far, a[k])
m1, m2 = a['mass1_source'], a['mass2_source']
ok = (far < 1) & (m2 > 3)
lp = [k for k in a.files if k.startswith('lnpdraw_mass1')][0]
o = dict(m1=m1, m2=m2, z=a['redshift'], dl=a['luminosity_distance'], dldz=a['dluminosity_distance_dredshift'],
         inc=a['inclination'], gps=a['time_geocenter'], ra=a['right_ascension'], dec=a['declination'],
         h=a['estimated_optimal_snr_H'], l=a['estimated_optimal_snr_L'], v=a['estimated_optimal_snr_V'],
         net=a['estimated_optimal_snr_net'], a1=a['spin1_magnitude'], a2=a['spin2_magnitude'],
         t1=a['spin1_polar_angle'], t2=a['spin2_polar_angle'], p1=a['spin1_azimuthal_angle'],
         p2=a['spin2_azimuthal_angle'], lnp=a[lp], w=a['weights'], lninc=a['lnpdraw_inclination'], far=far)
o = {k: np.asarray(x[ok], 'f8') for k, x in o.items()}
o['run'] = run_of(o['gps'])
np.savez_compressed(D + '/found.npz', **o)
print('kept', ok.sum(), 'of', len(ok), 'by run', np.bincount(o['run'], minlength=7))
