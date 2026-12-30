"""Run all independent checks without writing to the checkout."""
from pathlib import Path
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

ROOT = Path(__file__).resolve().parent
SCRIPTS = """
ward/full_vector_certificate ward/independent source/source_matrix source/orientation
rank allphases pointwise source/phase_crosscheck tail/tail_check core/exact core/symmetry
checks/algebra checks/variance angular_witness checks/diagnostic checks/trace_reduce
checks/fast_trace_reduce checks/angular_pilot
""".split()


def run(name):
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    env.pop("PYTHONOPTIMIZE", None)
    with tempfile.TemporaryDirectory() as work:
        return subprocess.check_output(
            [sys.executable, "-B", ROOT / (name + ".py")],
            cwd=work, env=env, text=True
        )


if __name__ == "__main__":
    with ThreadPoolExecutor(max_workers=3) as pool:
        for script, output in zip(SCRIPTS, pool.map(run, SCRIPTS)):
            print("##", script, flush=True)
            print(output.rstrip(), flush=True)
    print("## singular_check")
    print(run("singular_check").rstrip())
    print("Completed", len(SCRIPTS) + 1, "checks")
