"""Print log10 distances to the limiting remainder for the opening figure."""
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'explorations/bethe-cardy'))
from check_modular import limiting_remainder, remainder, wrap

if __name__ == '__main__':
    limit = limiting_remainder(1.5, 1)
    for n in range(4, 19, 2):
        errors = [abs(wrap(remainder(k, n, 1.5, 1, count=288)[0]-limit)) for k in 'BCD']
        print(n, *(f'{value:.6f}' for value in np.log10(errors)), flush=True)
