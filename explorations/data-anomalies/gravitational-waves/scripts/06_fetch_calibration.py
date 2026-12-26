"""Fetch the calibration estimates each analysis started from (the prior), O4 events only.
Usage: python -I 06_fetch_calibration.py DATA_DIR"""
import sys, os, json, re
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import h5py
from concurrent.futures import ThreadPoolExecutor
from remote_hdf5 import RangeFile
D = sys.argv[1]
files = {}
for rec in ('24406113', '20348006', '20348005', '20275769'):
    for f in json.load(open(f'{D}/z{rec}.json'))['files']:
        m = re.search(r'-(GW\d{6}_\d{6})-combined', f['key'])
        if m:
            files[m.group(1)] = (rec, f)


def one(name):
    rec, f = files[name]
    try:
        g = str(np.load(f'{D}/pe/{name}.npz')['__group__'])
        r = RangeFile(f"https://zenodo.org/api/records/{rec}/files/{f['key']}/content", f['size'], block=1 << 17)
        r.lazy = True
        for _ in range(200):
            try:
                r.missing = None
                r.seek(0)
                a = h5py.File(r, 'r')[g]['priors']['analytic']
                out = {}
                for k in a:
                    if k.startswith('recalib') and 'frequency' not in k:
                        t = a[k][()]
                        t = t[0] if isinstance(t, np.ndarray) else t
                        t = t.decode() if isinstance(t, bytes) else str(t)
                        m = re.search(r'mu=([-\d.e]+), sigma=([-\d.e]+)', t)
                        if m:
                            out[k] = [float(m.group(1)), float(m.group(2))]
                return name, out, r.nreq
            except Exception:
                if r.missing is None:
                    raise
                r.fill(*r.missing)
    except Exception as e:
        return name, {}, repr(e)[:100]


out = {}
with ThreadPoolExecutor(8) as ex:
    for n, o, q in ex.map(one, sorted(files)):
        out[n] = o
        print(n, len(o), q, flush=True)
json.dump(out, open(D + '/calibration_priors.json', 'w'))
