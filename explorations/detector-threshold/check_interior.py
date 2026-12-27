"""Analyse PLAN90 or run the full paired experiment with --run NEW_DIRECTORY."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import math
import subprocess
import numpy as np

HERE = Path(__file__).resolve().parent
PLAN = [(r, 900000+100*r+i, 12288//r) for r in (12,24) for i in range(480//r)]
ARCHIVE = HERE/"interior_blocks.txt"


def replay(folder, jobs):
    folder.mkdir(exist_ok=False)
    exe = folder/"interior"
    subprocess.run(["g++", "-std=c++17", "-O3", "-march=native",
                    str(HERE/"interior.cpp"), "-o", str(exe)], check=True)

    def simulate(key):
        output = subprocess.check_output([str(exe), *map(str, key)], text=True)
        return "\n".join(s.rstrip() for s in output.splitlines())+"\n"

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        data = "".join(pool.map(simulate, PLAN))
    (folder/ARCHIVE.name).write_text(data)
    print("Replay matches archive:", data == ARCHIVE.read_text())
    return data


def aggregate(data):
    rows = iter(data.splitlines())
    grouped = {}
    for r,seed,n in PLAN:
        assert list(map(int, next(rows).split())) == [r,seed,n]
        readings = np.array([list(map(float,next(rows).split())) for _ in range(16)])
        bounds = np.array([list(map(float,next(rows).split())) for _ in range(4)])
        assert readings.shape == (16,50) and bounds.shape == (4,6)
        grouped.setdefault(r,[]).append((readings.reshape(16,25,2),bounds.reshape(4,3,2)))
    assert next(rows,None) is None
    return grouped


def interval(moments,n,family=128):
    total, squares = moments
    m = total/n
    v = (squares-total*m)/(n-1)
    assert -1e-12 <= v <= .25*n/(n-1)+1e-12 and 0 <= m <= 1
    c = math.log(4*family/.01)
    half = math.sqrt(2*max(0,v)*c/n)+7*c/(3*(n-1))
    return f"{100*m:.3f} [{math.floor(max(0,m-half)*100000)/1000:.3f}, " \
           f"{math.ceil(min(1,m+half)*100000)/1000:.3f}]"


def report(data):
    count = 0
    for r,blocks in aggregate(data).items():
        cut = 96//r
        train = sum(a for a,b in blocks[:cut])
        test = sum(a for a,b in blocks[cut:])
        ceilings = sum(b for a,b in blocks[cut:])
        n = (len(blocks)-cut)*(12288//r)
        print(f"\nDensity {r}, held out {n}. Accuracy and outward 99% simultaneous limits (%).")
        for i,row in enumerate(test):
            j = np.argmax(train[i,:24,0])
            name = ("axis","reversal")[i//6] if i<12 else ("strong","weaker")[(i-12)//2]
            group = ("broad","bands","wider")[i%3] if i<12 else "plain"
            t = i//3%2 if i<12 else i%2
            line = f"{name:8s} {group:6s} SD 1e-{10+4*t}  k={j-15:3d}  {interval(row[j],n)}"
            if i<12:
                line += "  energy "+interval(row[24],n)
                count += 1
            print(line)
            count += 1
        print("Upper bounds at SD 1e-10, 1e-14 and .0096 (use upper endpoints)")
        for i,group in enumerate(ceilings):
            print(("axis","reversal","strong","weaker")[i],
                  *[interval(m,n) for m in group])
            count += 3
    assert count == 80


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path)
    parser.add_argument("--jobs", type=int, default=4)
    options = parser.parse_args()
    report(replay(options.run.resolve(),options.jobs) if options.run else ARCHIVE.read_text())
