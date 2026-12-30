"""Feed the Wick spin tensors through the full colour expansion from #151."""
import runpy
from pathlib import Path
import numpy as np

here = Path(__file__).resolve().parent
wick = runpy.run_path(str(here / 'wick.py'))
prior = runpy.run_path(str(here.parent / 'g49-finite-fi/source/source_matrix.py'))
K = wick['K']
spin = prior['toZ'](K)
assert np.array_equal(prior['toC'](spin), K)  # no rounding
assert np.array_equal(spin, prior['ikkt'](prior['one']))
raw = prior['source'](spin)
target = prior['target']
assert raw.shape == (44, 72, 72)
i = prior['j']
one = prior['one']
# For the converted (2.26) both lambda-matter blocks carry the opposite
# sign. Keep the fundamental mass unchanged. Odd order is fixed throughout.
for orientation in [1, -1]:
    m = raw.copy()
    m[:, 24:56, 56:] *= orientation
    m[:, 56:, 24:56] *= orientation
    # P = exp(-i pi/4) diag(-1,1,orientation,orientation).
    signs = np.repeat([-1, 1, orientation], [24, 32, 16])
    pair = np.outer(signs, signs).astype(object) * (-i)
    assert np.array_equal(m * pair, target)
    assert (-i)**36 * int(signs.prod()) == one
    print('Wick to sampler, mixed sign', orientation, 'entries', m.size,
          'nonzero', np.count_nonzero(m), 'determinant +1')
