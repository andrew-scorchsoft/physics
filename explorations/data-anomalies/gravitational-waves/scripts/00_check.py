"""Do our partial samples reproduce the published numbers? (open half only)
Usage: python -I 00_check.py DATA_DIR SPLIT.csv"""
import sys, os, glob
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import h5py
from common import *
D, split = sys.argv[1:3]
C = catalogue(D, split, 'open')
S, _ = samples(D, C['name'])
import json
allev = json.load(open(D + '/gwtc.json'))['events'].values()
c = [v for v in allev if v['catalog.shortName'] == 'GWTC-6.0' and v['far'] < 1 and v['commonName'] != 'GW250210_123213']
print('GWTC-6.0 candidates with false alarm rate under one a year:', len(c), '(release page says 67)')
T = {}
for f in glob.glob(D + '/*PESummaryTable.hdf5'):
    for r in h5py.File(f)['summary_info'][:]:
        T[r['gw_name'].decode(), r['result_samples_key'].decode()] = r
for par in ('chirp_mass_source', 'chi_eff', 'redshift', 'network_matched_filter_snr'):
    d, w = [], []
    for i, n in enumerate(C['name']):
        f = f'{D}/pe/{n}.npz'
        if not os.path.exists(f):         # O1 and O2 are not in these summary tables
            continue
        g = str(np.load(f)['__group__'])
        if (n, g) in T:
            t = T[n, g]
            d.append(np.nanmedian(S[par][i]) - t[par + '_median'])
            w.append((t[par + '_upper'] + t[par + '_lower']) / 3.29)
    d, w = np.array(d), np.array(w)
    print(f'{par}: {len(d)} events, median offset {np.nanmedian(d/w):+.3f} sigma, scatter {np.nanstd(d/w):.3f} (expect about 0.036)')
i = np.flatnonzero(C['name'] == 'GW150914_095045')
print('names like GW150914 in open half:', [n for n in C['name'] if n < 'GW18'])
