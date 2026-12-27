"""Summarise HIGH90 or replay with --run NEW_DIRECTORY."""
from concurrent.futures import ThreadPoolExecutor
from io import StringIO
from pathlib import Path
import argparse
import subprocess
import numpy as np
from check_interior import interval

HERE = Path(__file__).resolve().parent
SEEDS = range(906400,906464)
ARCHIVE = HERE/"higher_blocks.txt"


def replay(folder, jobs):
    folder.mkdir(exist_ok=False)
    exe = folder/"higher"
    subprocess.run(["g++", "-std=c++17", "-O3", "-march=native",
                    str(HERE/"higher.cpp"), "-o", str(exe)], check=True)
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        data = "".join(pool.map(
            lambda seed: subprocess.check_output([str(exe),str(seed)],text=True),SEEDS))
    (folder/ARCHIVE.name).write_text(data)
    print("Replay matches archive:",data == ARCHIVE.read_text())
    return data


def report(data):
    a = np.loadtxt(StringIO(data))
    assert a.shape == (64,19) and np.array_equal(a[:,0],list(SEEDS))
    stats = a[:,1:].sum(axis=0).reshape(-1,2)
    assert np.array_equal(stats[0],stats[1])
    print("rho=64, 16,384 draws. Outward 99% simultaneous limits (%).")
    for i,design in enumerate(("broad","bands","wider","equal")):
        print(design,"energy",interval(stats[2*i],16384,9),
              "log",interval(stats[2*i+1],16384,9))
    print("All-design bound, SD .0096 (use upper endpoint)",interval(stats[8],16384,9))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path)
    parser.add_argument("--jobs", type=int, default=4)
    options = parser.parse_args()
    report(replay(options.run.resolve(), options.jobs) if options.run else ARCHIVE.read_text())
