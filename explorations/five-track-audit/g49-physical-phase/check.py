"""Run the phase checks and the prerequisite suite from an arbitrary directory."""
from pathlib import Path
import os
import subprocess
import sys
import tempfile

here = Path(__file__).resolve().parent
env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
env.pop('PYTHONOPTIMIZE', None)
tests = ['wick-axis-check', 'wick_disk_check', 'mixed_dotted_check', 'challenge',
         'bridge', 'dhkm_coefficients', 'susy_reduction', 'susy_scope', 'normalisation']
with tempfile.TemporaryDirectory() as work:
    for name in tests:
        print('##', name, flush=True)
        subprocess.run([sys.executable, '-B', here / (name + '.py')],
                       cwd=work, env=env, check=True)
    print('Completed', len(tests), 'phase checks. Running #151.', flush=True)
    subprocess.run([sys.executable, '-B', here.parent / 'g49-finite-fi/check.py'],
                   cwd=work, env=env, check=True)
