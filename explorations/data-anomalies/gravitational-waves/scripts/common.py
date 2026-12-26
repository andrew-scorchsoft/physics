"""Shared helpers: loading one half of the data, sky and time conversions, the matched
set of simulated detections, and p-value helpers."""
import json, csv, os, glob
import numpy as np
from scipy import stats

RUNS = ['O1', 'O2', 'O3a', 'O3b', 'O4a', 'O4b', 'O4c']
EDGES = [1126051217, 1137254418, 1187733619, 1253977219, 1366000000, 1389456019, 1422118819, 1448000000]
COLS = ['ra', 'dec', 'psi', 'phase', 'geocent_time', 'theta_jn', 'iota', 'psi_J', 'chirp_mass', 'mass_ratio',
        'mass_1_source', 'mass_2_source', 'chirp_mass_source', 'redshift', 'luminosity_distance', 'chi_eff',
        'chi_p', 'a_1', 'a_2', 'cos_tilt_1', 'cos_tilt_2', 'phi_12', 'phi_jl', 'final_spin', 'final_mass',
        'network_optimal_snr', 'network_matched_filter_snr', 'network_precessing_snr',
        'network_33_multipole_snr', 'H1_L1_time_delay', 'log_likelihood'] + \
       [f'{d}_{x}' for d in ('H1', 'L1', 'V1') for x in ('optimal_snr', 'matched_filter_snr_abs', 'matched_filter_snr_angle')]


def run_of(gps):
    return np.searchsorted(EDGES, gps, side='right') - 1


def leaps(gps):
    return 18 if np.isscalar(gps) else np.where(gps > 1167264018, 18, 17)


def jd_ut(gps):
    return 2444244.5 + (np.asarray(gps, float) - leaps(np.asarray(gps, float))) / 86400


def gmst(gps):
    """Greenwich sidereal angle, radians (good to about a second)."""
    d = jd_ut(gps) - 2451545.0
    return np.radians((280.46061837 + 360.98564736629 * d) % 360)


def utc_hour(gps):
    return ((jd_ut(gps) - 0.5) % 1) * 24


def moon_phase(gps):
    return ((jd_ut(gps) - 2451550.1) / 29.530588853) % 1


def year_phase(gps):
    return ((jd_ut(gps) - 2451544.5) / 365.2422) % 1


def vec(ra, dec):
    return np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], -1)


GAL = vec(np.radians(192.85948), np.radians(27.12825))
ECL = np.array([0, -np.sin(np.radians(23.4393)), np.cos(np.radians(23.4393))])
CMB = vec(np.radians(167.942), np.radians(-6.944))


def catalogue(D, split, half):
    """Every event in this half, with catalogue numbers only."""
    want = {r['event'] for r in csv.DictReader(open(split)) if r['half'] == half}
    ev = [v for v in json.load(open(D + '/gwtc.json'))['events'].values() if v['commonName'] in want]
    ev.sort(key=lambda v: v['GPS'])
    g = lambda k: np.array([np.nan if v[k] is None else v[k] for v in ev], float)
    c = dict(name=np.array([v['commonName'] for v in ev]), gps=g('GPS'), far=g('far'), snr=g('network_matched_filter_snr'),
             mc=g('chirp_mass_source'), m2=g('mass_2_source'), chieff=g('chi_eff'), z=g('redshift'), pastro=g('p_astro'))
    c['run'] = run_of(c['gps'])
    c['good'] = (c['far'] < 1) | (c['run'] < 2)
    return c


def samples(D, names, n=1200):
    """Dictionary of arrays [event, sample]; repeats rows if an event has fewer than n."""
    out = {k: np.full((len(names), n), np.nan) for k in COLS}
    cal = {}
    for i, nm in enumerate(names):
        f = glob.glob(f'{D}/pe/{nm}*.npz')          # early events have short names in the catalogue
        if not f:
            continue
        a = np.load(f[0])
        m = len(a['ra'])
        idx = np.arange(n) % m
        for k in COLS:
            if k in a:
                out[k][i] = a[k][idx]
        cal[nm] = {k: a[k] for k in a.files if k.startswith('recalib') and 'frequency' not in k}
    return out, cal


def ecdf_gaps(x, ref_sorted):
    """Largest excess and largest deficit of the sample's running total against the reference."""
    u = np.searchsorted(ref_sorted, np.sort(x)) / len(ref_sorted)
    i = np.arange(len(x))
    return np.max((i + 1) / len(x) - u), np.max(u - i / len(x))


def kuiper(phase, ref_sorted):
    """Kuiper's V between a circular sample and a (sorted) reference sample."""
    return sum(ecdf_gaps(phase, ref_sorted))


def mc_p(obs, null, side='high'):
    null = np.asarray(null)
    hi = (1 + np.sum(null >= obs)) / (1 + len(null))
    lo = (1 + np.sum(null <= obs)) / (1 + len(null))
    return hi if side == 'high' else lo if side == 'low' else min(1, 2 * min(hi, lo))


def z_test(x, mu, mu_se=0.0):
    """Two-sided t-type test that per-event averages x have mean mu."""
    x = x[np.isfinite(x)]
    se = np.hypot(x.std(ddof=1) / np.sqrt(len(x)), mu_se)
    t = (x.mean() - mu) / se
    return x.mean(), t, 2 * stats.t.sf(abs(t), len(x) - 1), len(x)
