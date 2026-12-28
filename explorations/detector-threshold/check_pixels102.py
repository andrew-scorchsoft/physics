"""Recompute the PLAN102 confidence limits. --run NEW_DIR repeats the actual simulation."""
import argparse
import subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from io import StringIO

import numpy as np

from check_interior import interval

HERE = Path(__file__).resolve().parent
CAL = range(1020000, 1020008)
TEST = range(1020100, 1020228)
CALFILE = "calibration102.txt"
TESTFILE = "pixel_blocks102.txt"


def read(data, seeds, width):
    a = np.loadtxt(StringIO(data))
    if (a.shape != (len(seeds), width + 1) or
            not np.array_equal(a[:, 0], list(seeds)) or not np.isfinite(a).all()):
        raise ValueError("Wrong seeds, missing blocks or nonfinite output")
    return a[:, 1:]


def calibrate(data):
    norms = read(data, CAL, 128)
    scale = float(np.median(norms))
    if np.any(norms < 0) or not (scale > 0):
        raise ValueError("No positive scale")
    return scale


def report(data):
    blocks = read(data, TEST, 222).reshape(len(TEST), 111, 2)
    sums, squares = blocks.transpose(2, 0, 1)
    assert np.all(sums >= squares-1e-10) and np.all(sums <= 128)
    assert np.all(128*squares >= sums*sums-1e-8)
    a = blocks[:, :108].reshape(len(TEST), 27, 4, 2)[:, :, :3]
    assert np.array_equal(np.rint(a*[4, 16]), a*[4, 16])
    n = 128*len(TEST)
    total = blocks.sum(0)
    grids = total[:108].reshape(3, 3, 3, 4, 2)
    print("Simultaneous 99% intervals (%). Columns are contrast, width, noise, "
          "log, count, energy, coupled pixel ceiling.")
    for c, group in zip((.5, .75, .9), grids):
        for width, array in zip((4, 8, 16), group):
            for alpha, row in zip((.0001, .01, 1), array):
                print(c, width, alpha, *(interval(m, n, 111) for m in row))
        print("Disjoint designs SD .0096", c,
              interval(total[108+(.5, .75, .9).index(c)], n, 111))


def replay(folder, jobs):
    folder.mkdir(exist_ok=False)
    exe = folder/"pixels"
    subprocess.run(["g++", "-std=c++17", "-O3", "-march=native",
                    str(HERE/"pixels102.cpp"), "-o", str(exe)], check=True)

    def run(seeds, filename, ref):
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            data = "".join(pool.map(
                lambda s: subprocess.check_output([str(exe), str(s), str(ref)], text=True),
                seeds))
        (folder/filename).write_text(data)
        print(filename, "identical to archive", data == (HERE/filename).read_text())
        return data

    cal = run(CAL, CALFILE, 0)
    return cal, run(TEST, TESTFILE, calibrate(cal))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path)
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()
    cal, data = (replay(args.run.resolve(), args.jobs) if args.run else
                 ((HERE/CALFILE).read_text(), (HERE/TESTFILE).read_text()))
    print("Calibration scale", calibrate(cal))
    report(data)
