"""Runs the four decisive checks (about a minute). Needs numpy, scipy and mpmath."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import laplace, supervertex, fivepoint, regularity

r = {}
for name, m in (("six points, Laplacian (exact fractions)", laplace),
                ("uniqueness lemma (exact, mod a prime)", supervertex),
                ("five points (floating point) and 11D signs (exact)", fivepoint),
                ("five-point residues move into 11D, levels 1-3 (60 digits)", regularity)):
    print("\n==", name); r[name] = bool(m.main())
print()
for k, v in r.items(): print("PASS" if v else "FAIL", k)
raise SystemExit(0 if all(r.values()) else 1)
