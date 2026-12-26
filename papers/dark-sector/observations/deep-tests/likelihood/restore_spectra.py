"""Regenerate four full native CLASS spectra at the recorded tight Planck best fits."""
import os
from pathlib import Path
import subprocess
import sys

solver=Path(sys.argv[1]).resolve()
source=Path(sys.argv[2]).resolve()
folder=Path(__file__).resolve().parent/'precision'
for scope in ('full','fixed'):
    for model in ('reference','weak'):
        label=scope+'_'+model
        original=folder/(label+'.ini')
        content=original.read_text().splitlines()
        root=folder/(label+'_')
        content=[('root = '+str(root) if line.startswith('root =') else line) for line in content]
        import tempfile
        with tempfile.TemporaryDirectory() as temp:
            ini=Path(temp)/'restore.ini';ini.write_text('\n'.join(content)+'\n')
            subprocess.run([str(solver),str(ini)],cwd=source,env=dict(os.environ,WARD_MODEL=model,WARD_F0='.999',WARD_X0='64',OMP_NUM_THREADS='1'),check=True)
        spectrum=folder/(label+'__cl_lensed.dat')
        spectrum.replace(folder/(label+'_native.dat'))
