"""Fetch the parts we need: about 1200 posterior samples per event (one waveform
model, IMRPhenomXPHM, for every event so that all runs are treated alike) and an evenly
spaced sample of the collaboration's simulated signals.
Usage: python -I 01_fetch.py DATA_DIR   (Zenodo record lists z<id>.json must be there)"""
import sys, os, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import h5py
from concurrent.futures import ThreadPoolExecutor
from remote_hdf5 import RangeFile

D = sys.argv[1]
OUT = os.path.join(D, 'pe')
os.makedirs(OUT, exist_ok=True)


def url(rec, key):
    return f'https://zenodo.org/api/records/{rec}/files/{key}/content'


def event_files():
    for rec in ('24406113', '20348006', '20348005', '20275769', '22685054', sys.argv[2]):
        for f in json.load(open(os.path.join(D, f'z{rec}.json')))['files']:
            k = f['key']
            if '-GW' not in k or 'SummaryTable' in k or 'nocosmo' in k or not k.endswith(('.h5', '.hdf5')):
                continue
            name = [p for p in k.replace('_PEData', '-').split('-') if p.startswith('GW') and not p.startswith('GWTC')][0]
            yield rec, name, k, f['size']


def choose(keys):
    c = [k for k in keys if 'XPHM' in k]
    for want in ('XPHM-SpinTaylor:Bilby', 'XPHM-SpinTaylor'):
        m = [k for k in c if k.endswith(want)]
        if m:
            return m[0]
    m = [k for k in c if k.endswith('XPHM')]
    return m[0] if m else (c[0] if c else None)


def one(job):
    rec, name, key, size = job
    path = os.path.join(OUT, name + '.npz')
    if os.path.exists(path):
        return
    try:
        r = RangeFile(url(rec, key), size, block=1 << 17)
        r.lazy = True                    # h5py holds a global lock, so download outside it
        for _ in range(200):
            try:
                r.missing = None
                r.seek(0)
                h = h5py.File(r, 'r')
                groups = [k for k in h if k not in ('history', 'version')]
                g = choose(groups) or ([k for k in groups if 'Mixed' in k or 'PHM' in k or 'Pv2' in k] or groups)[0]
                d = h[g]['posterior_samples']
                n, dt, off = len(d), d.dtype, d.id.get_offset()
                if off is None:
                    # older files: compressed blocks of 4096 rows already in random order; one block will do
                    j = (n // 4096 // 2) * 4096
                    block = (d[j:min(j + 4096, n)][::3] if n > 8192 else d[:][:: max(1, n // 1200)])[:1200]
                break
            except Exception:
                if r.missing is None:
                    raise
                r.fill(*r.missing)
        r.lazy = False
        # Rows are stored in order of increasing likelihood in the newer files, so rows must be
        # spread evenly through the whole table: 300 starting points, 4 (or 2) rows each.
        k = 4 if dt.itemsize < 4000 else 2
        starts = ((np.arange(300) + .5) / 300 * (n - k)).astype(int)
        if off is not None:
            s = np.frombuffer(r.rows(off, dt.itemsize, starts, k), dt)
        else:
            s = block
        cols = {c: s[c].astype('f8' if 'time' in c else 'f4') for c in s.dtype.names if s.dtype[c].kind in 'fiu'}
        np.savez_compressed(path, __group__=g, __groups__=np.array(groups), __n__=n, __rec__=rec, **cols)
        print(name, g, n, r.nreq, round(r.nbytes / 1e6, 1), flush=True)
    except Exception as e:
        print('FAILED', name, repr(e)[:200], flush=True)


with ThreadPoolExecutor(8) as ex:
    list(ex.map(one, event_files()))

path = os.path.join(D, 'injections.npz')
if not os.path.exists(path):
    f = [f for f in json.load(open(os.path.join(D, 'z22286569.json')))['files']
         if 'mixture-real' in f['key'] and 'polar' in f['key']][0]
    r = RangeFile(url('22286569', f['key']), f['size'])
    h = h5py.File(r, 'r')
    d = h['events']
    n = len(d)
    off, dt = d.id.get_offset(), d.dtype
    get = lambda a: np.frombuffer(r._get(off + int(a) * dt.itemsize, off + int(a + 5000) * dt.itemsize), dt)
    with ThreadPoolExecutor(6) as ex:                      # 1.0 million of 2.58 million rows
        parts = list(ex.map(get, np.linspace(0, n - 5000, 200).astype(int)))
    s = np.concatenate(parts)
    np.savez_compressed(path, __n__=n, __total_generated__=h.attrs['total_generated'],
                        __time__=h.attrs['total_analysis_time'], **{c: s[c] for c in s.dtype.names})
    print('injections', n, r.nbytes / 1e6)
