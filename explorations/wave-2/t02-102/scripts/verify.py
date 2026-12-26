"""Run every check: python scripts/verify.py (about a minute; needs mpmath only)."""
import subprocess, sys, pathlib
here = pathlib.Path(__file__).parent
bad = []
for f in ("delta0.py", "functional.py", "vs.py", "evader.py", "sharp.py"):
    print("=" * 8, f, flush=True)
    if subprocess.run([sys.executable, f], cwd=here).returncode: bad.append(f)
print("ALL CHECKS PASSED" if not bad else f"FAILED: {bad}")
sys.exit(bool(bad))
