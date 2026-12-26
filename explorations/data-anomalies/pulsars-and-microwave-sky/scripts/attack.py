"""After the hidden half was opened: try to explain the NANOGrav/European mismatch (P27). Exploratory, not a new test."""
from pulsar_tests import *
from pulsar_tests import _published
from decimal import Decimal
H, O = (_published(Set(split_pulsars(h))) for h in ('hidden', 'open')); A = H + O
pull = lambda R: np.array([(r[2] - r[4]) / np.hypot(r[3], r[5]) for r in R])
for r, q in sorted(zip(A, pull(A)), key=lambda t: -abs(t[1])):
    print(f"{r[0]:11s}{r[1]:6s} NG {r[2]:9.4f}+-{r[3]:.4f}  EPTA {r[4]:9.4f}+-{r[5]:.4f} pull {q:+.2f} ecl.lat {r[6]:+.0f}" + (' *hidden' if r in H else ''))
def show(lab, R, q=None):
    q = pull(R) if q is None else q; x = np.sum(q ** 2); print(f'{lab:58s} n={len(q):2d} chi2={x:6.1f} p={stats.chi2.sf(x, len(q)):.2g} needed error scale {np.sqrt(x/len(q)):.2f}')
def rounded(R):
    """Worst case for rounding: every European error is as large as its printed digit allows, and values are rounded too."""
    out = []
    for r in R:
        d = Decimal(str(r[5])); u = 10.0 ** d.as_tuple().exponent
        out.append((r[2] - r[4]) / np.sqrt(r[3] ** 2 + (r[5] + u / 2) ** 2 + u * u / 12))
    return np.array(out)
for lab, R in (('open', O), ('hidden', H), ('both', A)):
    show(lab + ' as locked', R); show(lab + ', worst-case rounding of European errors', R, rounded(R))
    for k in (('PX',), ('PMRA', 'PMLAM'), ('PMDEC', 'PMBET')): show(lab + ' ' + '/'.join(k), [r for r in R if r[1] in k])
q = pull(A); m = np.argmax(np.abs(q)); show('both, largest one removed', None, np.delete(q, m)); show('both, largest three removed', None, np.sort(np.abs(q))[:-3])
low = np.array([abs(r[6]) < 15 for r in A]); show('both, within 15 deg of the ecliptic', None, q[low]); show('both, further out', None, q[~low])
px = np.array([r[1] == 'PX' for r in A]); w = np.array([np.hypot(r[3], r[5]) for r in A])[px] ** -2.; d = np.array([r[2] - r[4] for r in A])[px]
print('parallax NG minus EPTA: weighted mean %.4f +- %.4f mas;' % (np.sum(w * d) / w.sum(), w.sum() ** -.5), 'pulls', np.round(q[px], 1), 'mean pull', q[px].mean().round(2), '+-', round(px.sum() ** -.5, 2))
# red-noise pulsars worse?
rn = np.array(['RNAMP' in par(r[0]) for r in A]); show('both, pulsars where NANOGrav models slow drifts', None, q[rn]); show('both, others', None, q[~rn])
noj = [r for r in H if r[0] != 'J1455-3330']; show('hidden without J1455-3330 (already explained, 2506.03597)', noj); show('  same, worst-case rounding', noj, rounded(noj))
# same comparison with NANOGrav's other (wideband) analysis of the same observations
import pulsar_tests, common
nb = pulsar_tests.par; pulsar_tests.par = lambda n: common.par(n, 'wideband')
W = [r for h in ('hidden', 'open') for r in _published(Set(split_pulsars(h)))]; show('both, NANOGrav wideband version', W)
key = {(r[0], r[1]): r for r in A}; J = [(key[(r[0], r[1])], r) for r in W if (r[0], r[1]) in key and r[1] == 'PX']
print('parallax narrowband / wideband / European:', '; '.join(f'{a[0]} {a[2]:.2f}/{b[2]:.2f}/{a[4]:.2f}' for a, b in J))
d = np.array([r[2] - r[4] for r in W if r[1] == 'PX']); w = np.array([np.hypot(r[3], r[5]) for r in W if r[1] == 'PX']) ** -2.; print('wideband parallax offset %.4f +- %.4f' % (np.sum(w * d) / w.sum(), w.sum() ** -.5))
