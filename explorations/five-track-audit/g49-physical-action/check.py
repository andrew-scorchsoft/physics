"""Rerun the quick calculations behind README.md and test the numbers it relies on."""
import os, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
H = os.path.join(os.path.dirname(os.path.abspath(__file__)), "code")
one = lambda t, label: all(abs(complex(x) - 1) < 1e-6 for x in re.findall(r"[-\d.e]+[+-][\d.e+-]*j", re.search(re.escape(label) + r"\s*\[(.*?)\]", t, re.S)[1].replace(" ", "")))
def cross(t):
    good = one(t, "disk derived  ") and one(t, "printed x i on ll,tt,a") and one(t, "kappa=+1") and one(t, "sx=-1 (SUSY):")
    bad = one(t, "printed (4.11), uniform raising") or one(t, "disk derived, I2 -> -I2") or one(t, "kappa=-1")
    return good and not bad and "Hermitian fields: (1+0j)" in t
ok = lambda t: True
JOBS = [("cross_check_actions.py", ["2"], cross), ("deformed_sum.py", [], lambda t: t.count("sigma_-1: True") == 3),
        ("lead_quartic.py", [], ok), ("reduction/verifyA.py", [], ok), ("measure/t4_cluster.py", [], lambda t: "128 (0.9979" in t),
        ("measure/t6_constants.py", [], lambda t: "sigma_{-1} q^k): True" in t)]
JOBS += [(f"d5d9/check_{n}.py", [], ok) for n in ("twist", "wwww", "aaww", "appB")]
JOBS += [(f"disk/{n}.py", [], ok) for n in ("twist_correlators", "amplitude_D5D9", "unitarity_levels", "colour_and_pco", "aaww_chichi")]
JOBS += [(f"fermion/{n}.py", [], ok) for n in ("cubic", "moment", "extras")]
JOBS += [("fermion/fourfermion.py", [], lambda t: not re.search(r"residue mismatches\s+[1-9]", t.split("PRINTED")[0])),
         ("fermion/susycheck.py", [], lambda t: bool(re.search(r"derived, kappa=\+1.*e-1\d\]", t))),
         ("referee/contact.py", [], ok), ("referee/aaww.py", [], ok), ("referee/susy.py", [], lambda t: "<== SUSY" in t)]
def go(j):
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
    d, f = os.path.split(os.path.join(H, j[0]))
    p = subprocess.run([sys.executable, f] + j[1], cwd=d, env=env, capture_output=True, text=True)
    try: return j[0], p.returncode == 0 and j[2](p.stdout), p.stderr[-300:]
    except Exception as e: return j[0], False, repr(e)
with ThreadPoolExecutor(4) as ex: R = list(ex.map(go, JOBS))
for n, g, e in R: print("PASS" if g else "FAIL", n, "" if g else e)
print(sum(g for _, g, _ in R), "of", len(R), "passed"); sys.exit(not all(g for _, g, _ in R))
