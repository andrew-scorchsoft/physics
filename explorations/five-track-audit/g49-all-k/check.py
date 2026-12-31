"""Run every quick check in this folder. Takes about two minutes on four cores.

    python explorations/five-track-audit/g49-all-k/check.py          quick set
    python explorations/five-track-audit/g49-all-k/check.py --slow   adds the slower scans and integrals

Needs numpy, scipy, sympy, python-flint and a C compiler (gcc). Works in a temporary copy, so nothing here is changed.
EXPECT holds the output that decides each main claim. A zero exit code means every script ran and those outputs were found. The written proofs are separate: PROOF.md and PHASE.md.
"""
import concurrent.futures as cf, os, re, shutil, subprocess, sys, tempfile, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
WICK = str(ROOT / "explorations/five-track-audit/g49-physical-phase/wick.py")
QUICK = [
    ("phase", "act.py"), ("phase", "cov.py"), ("phase", "crossing.py"), ("phase", "tree.py"), ("phase", "mut.py", WICK),
    ("phase", "fact.py"), ("phase", "kappa.py"), ("phase", "gam49.py"),
    ("ward", "split.py"), ("ward", "exact_ward.py"), ("ward", "map_newmc.py"), ("ward", "family.py"), ("ward", "mcan.py"),
    ("ward", "treeK.py", "3", "1", "100"), ("ward", "lemmaK.py"),
    ("local", "norm.py"), ("local", "eh_run.py"), ("local", "residue.py"), ("local", "const.py"),
    ("local", "k3.py", "2", "1"), ("local", "k3.py", "3", "1"),
    ("geometry", "t1.py"), ("geometry", "t2.py"), ("geometry", "t3.py"), ("geometry", "offblock.py"), ("geometry", "resid.py"),
    ("geometry", "ref_t5.py"), ("geometry", "ref_t6.py"), ("geometry", "ref_t7.py"), ("geometry", "ref_comb.py"),
    ("literal", "rankw.py"), ("literal", "an.py"),
    ("geometry/final", "loc.py"), ("geometry/final", "decay.py"), ("geometry/final", "jk2.py"),
]
SLOW = [("phase", "t11.py"), ("ward", "valleys.py"), ("ward/k3", "trace_check.py"), ("geometry", "scale.py"),
        ("geometry", "ref_t4.py"), ("geometry", "ref_t2.py", "R", "75", "1"), ("geometry", "ref_t2.py", "noF", "60", "2"),
        ("geometry", "ref_t3.py", "80", "1"), ("geometry", "ref_t3b.py", "90", "11")]

EXPECT = {
    "crossing.py": [r"I2 = 2\*C ; control I1 = -C"],
    "tree.py": [r"printed-C10 action.*\(True, True\)", r"C10->-C10: \(False, True\)", r"transverse flip: \(False, True\)", r"s=t=1: \(False, False\)"],
    "mut.py": [r"assertions still pass with C10 -> -C10"],
    "exact_ward.py": [r"rank M=70 Pf=0 divJ=0 dV\.J=0", r"violated first-order eqs 702"],
    "map_newmc.py": [r"residual [\d.]+e-1\d"],
    "family.py": [r"nullity 0 dim", r"nullity 8 dim allowed V 3"],
    "mcan.py": [r"\(1,-1\) +\+0\.218", r"literal +\+0\.024"],
    "treeK.py": [r"k=3 configs 100: max.*?= 1?\d\.\d"],
    "norm.py": [r"cluster: mu_2\(sep\)/\(mu_1\^2/2\) = 1\.0000"],
    "eh_run.py": [r"zeta=3\.7 z=1 X2= 1\.50000000"],
    "const.py": [r"4 mine/SWY 1 .*prefactor\)/SWY 1 ", r"\(10, True\)"],
    "k3.py": [r"RATIO \((0\.99999999|1\.00000000)"],
    "t3.py": [r"= 1\.49\d|= 1\.50\d"],
    "resid.py": [r"k<=12 OK"],
    "ref_t5.py": [r"near outer slope 20\.0", r"far outer slope 7\.9\d* bound 8 \| inner slope -7\.9"],
    "ref_t6.py": [r"10 chi\(K\)= 18000 .* True"],
    "ref_comb.py": [r"mean 1\.77"],
    "rankw.py": [r"left contraction: rank 40", r"kappa=1 reading\): 24"],
    "loc.py": [r"^3 res.*\((0\.99999999|1\.00000000)"],
    "decay.py": [r"slopes \[(1\.9|2\.0)\d* +(2\.9|3\.0)"],
    "jk2.py": [r"minus claim: 0 "],
    "an.py": [r"\(1, 1j\) X= \(0\.44-0\.064j\)"],
}

def run(job, base):
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", PYTHONWARNINGS="ignore",
               G49_SAMPLER=str(ROOT / "papers/gravity/gravity-49/reviews/audit-v4/newmc.py"))
    start = time.time()
    p = subprocess.run([sys.executable, *job[1:]], cwd=base / job[0], env=env, capture_output=True, text=True)
    if p.returncode:
        return job, p.returncode, time.time() - start, p.stdout[-1500:] + p.stderr[-1500:]
    missing = [e for e in EXPECT.get(job[1], []) if not re.search(e, p.stdout, re.M)]
    return job, len(missing), time.time() - start, p.stdout.rstrip() + "".join(f"\nMISSING: {e}" for e in missing)

def main():
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp) / "g49"
        shutil.copytree(HERE, base, ignore=shutil.ignore_patterns("__pycache__", "reviews"))
        subprocess.run(["gcc", "-O3", "-ffast-math", "-shared", "-fPIC", "-o", "dp.so", "dp.c"], cwd=base / "geometry", check=True)
        jobs = QUICK + (SLOW if "--slow" in sys.argv else [])
        failed = 0
        with cf.ThreadPoolExecutor(min(4, os.cpu_count() or 1)) as pool:
            for job, code, secs, out in pool.map(lambda j: run(j, base), jobs):
                name = "/".join((job[0], " ".join(Path(a).name for a in job[1:])))
                print(f"=== {name}: {'ok' if code == 0 else 'FAILED'} ({secs:.0f}s)\n{out}\n", flush=True)
                failed += code != 0
        print(f"{len(jobs) - failed} of {len(jobs)} scripts passed")
        return bool(failed)

if __name__ == "__main__":
    sys.exit(main())
