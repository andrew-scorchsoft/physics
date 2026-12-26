"""Re-runs every decisive check for T18-01. About a minute.  python verify.py"""
import kill_lp, mimic, passive, published, responses, whole_system

for title, f in (('1. Published numbers (arXiv:1308.4239)', published.main),
                 ('2. Kill test: exact linear programming', kill_lp.main),
                 ('3. Theorem 2: classical mechanics matches all 1-, 2-, 3-point functions', mimic.main),
                 ('4. Theorem 3: energy-conserving, passive imitator of two-point data', passive.main),
                 ('5. Theorem 4: responses add nothing at higher order', responses.main),
                 ('6. Theorems 2A and 2B: one system, all observables, all times, bounded energy', whole_system.main)):
    print(title)
    r = f()
    if title.startswith('2'):
        assert all(k[1] != 'INFEASIBLE' and k[1] != 'UNDECIDED' for k in r)
print('All checks passed.')
