"""One look at the hidden half, for the eight locked claims only (plus M20, the stated companion)."""
import os, sys, common, sparc, manga, sdss, tables
out = os.path.join(common.HERE, 'results', 'hidden.csv')
if os.path.exists(out): sys.exit('Already run. One look only.')
common.ONLY = {'H1', 'M17', 'M19', 'M20', 'C7', 'S15', 'M6b', 'A4c', 'G8c'}
for f in (sparc.main, manga.main, sdss.main, tables.alfalfa, tables.cosmicflows): f('hidden')
common.save('hidden.csv')
