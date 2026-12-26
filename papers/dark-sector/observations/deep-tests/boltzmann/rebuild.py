"""Build the model from a pristine pinned upstream release in this directory.

Requires make, gcc, g++, Python 3. Pass a previously downloaded archive to
avoid network. Archive contents are extracted after pinned SHA-256 verification.
"""
import hashlib,shutil,subprocess,sys,tarfile,urllib.request
from pathlib import Path
BASE=Path(__file__).resolve().parent
ARCHIVE=BASE/'class_public.tar.gz'
URL='https://codeload.github.com/lesgourg/class_public/tar.gz/refs/tags/v3.3.4'
if len(sys.argv)>1:
    ARCHIVE=Path(sys.argv[1])
elif not ARCHIVE.exists():
    with urllib.request.urlopen(URL,timeout=120) as src, ARCHIVE.open('wb') as f:
        shutil.copyfileobj(src,f)
if hashlib.sha256(ARCHIVE.read_bytes()).hexdigest()!='35f2599f0eaa680d2f8198ddb7f70099df7c00a6c04f239c142cd8f3c420545c':
    raise RuntimeError('CLASS archive differs from the pinned release.')
src=BASE/'class_public-3.3.4'
if src.exists():
    raise SystemExit('Use a fresh directory without an existing class_public-3.3.4 source tree.')
with tarfile.open(ARCHIVE,'r:gz') as t:
    t.extractall(BASE,filter='data')
for solver in ('class-reference','class-ward'):
    if solver=='class-ward':
        subprocess.run([sys.executable,str(BASE/'apply_class.py'),str(src)],check=True)
    subprocess.run(['make','-j3','class'],cwd=src,check=True)
    shutil.copy2(src/'class',BASE/solver)
