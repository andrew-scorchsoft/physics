"""Stream the El-Badry+2021 wide-binary catalogue (Zenodo 4435257, 1.4 GB gzipped FITS)
and keep only near, low-chance-alignment pairs and the columns we need. Nothing else is stored.
usage: curl -sL URL | python3 -I fetch_gaia_binaries.py OUT.npy
"""
import sys, zlib, numpy as np
inp = sys.stdin.buffer
dec = zlib.decompressobj(31)
buf = bytearray()
def more():
    b = inp.read(1 << 20)
    if not b: return False
    buf.extend(dec.decompress(b)); return True
def header():
    cards = {}
    while True:
        while len(buf) < 2880: more()
        blk = bytes(buf[:2880]); del buf[:2880]
        for i in range(0, 2880, 80):
            c = blk[i:i+80].decode('latin1')
            if c.startswith('END '): return cards
            if '=' in c[:10]: cards[c[:8].strip()] = c[10:].split(' /')[0].strip().strip("'").strip()
header(); h = header()
m = {'K': '>i8', 'D': '>f8', 'E': '>f4', 'I': '>i2', 'L': 'S1', '4A': 'S4'}
n = int(h['TFIELDS']); names = [h[f'TTYPE{i}'] for i in range(1, n+1)]
dt = np.dtype([(names[i], m[h[f'TFORM{i+1}']]) for i in range(n)])
assert dt.itemsize == int(h['NAXIS1'])
base = ['source_id','ra','dec','parallax','parallax_error','pmra','pmdec','pmra_error','pmdec_error',
 'phot_g_mean_mag','bp_rp','ruwe','dr2_radial_velocity','dr2_radial_velocity_error','phot_bp_rp_excess_factor',
 'visibility_periods_used','ipd_frac_multi_peak','nu_eff_used_in_astrometry','astrometric_params_solved',
 'dr2_pmra','dr2_pmdec','dr2_pmra_error','dr2_pmdec_error','dr2_parallax','l','b','ecl_lat','ecl_lon',
 'scan_direction_strength_k2','scan_direction_mean_k2','parallax_pmra_corr','pmra_pmdec_corr']
keep = [c+s for c in base for s in '12' if c+s in names] + ['pairdistance','sep_AU','binary_type','R_chance_align']
print('missing', [c for c in base if c+'1' not in names], file=sys.stderr)
odt = np.dtype([(k, dt[k].newbyteorder('=')) for k in keep])
out = []; left = int(h['NAXIS2']); rs = dt.itemsize; seen = 0
while left:
    k = min(len(buf)//rs, left)
    if k < 2000 and k < left:
        if not more(): print('SHORT', left, file=sys.stderr); break
        continue
    a = np.frombuffer(bytes(buf[:k*rs]), dt); del buf[:k*rs]; left -= k; seen += k
    s = (a['parallax1'] > 4) & (a['R_chance_align'] < 0.1)
    if s.any():
        o = np.empty(s.sum(), odt)
        for c in keep: o[c] = a[c][s]
        out.append(o)
out = np.concatenate(out); print(seen, len(out), file=sys.stderr)
np.save(sys.argv[1], out)
