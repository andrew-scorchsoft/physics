"""G21 D87. Summarise block moments or replay the predeclared simulation.

    python check_sign.py
    python check_sign.py --run /tmp/replay --jobs 6
    python check_sign_trace.py /tmp/replay/*.jsonl

--run also replays stable noiseless scores as a sensitivity check. Use a
fresh directory. The C++ random distributions can vary between libraries.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from math import exp, log, pi, sqrt
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
BLOCKS = {1: 65536, 4: 32768, 16: 1024}
PLAN = [(r, 870000+100*r+i, n) for r,n in BLOCKS.items() for i in range(16)]
LOG = log(4*64/0.01)


def replay(out, jobs):
    out.mkdir(parents=True, exist_ok=False)
    exe = out / "finite_sign"
    subprocess.run(["g++", "-std=c++17", "-O3", "-march=native",
                    str(HERE/"finite_sign.cpp"), "-o", str(exe)], check=True)

    def run(key):
        r, seed, n = key
        args = [str(exe), str(r), str(seed), str(n), "0"]
        raw = subprocess.check_output(args+[str(out/f"{seed}.jsonl")], text=True)
        alt = subprocess.check_output(args+["/dev/null", "stable"], text=True)
        return raw, alt

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        records = list(pool.map(run, PLAN))
    for name, lines in zip(("sign_blocks.txt", "sign_stable.txt"), zip(*records)):
        (out/name).write_text("".join(lines))


def load(path):
    records = {}
    for line in path.read_text().splitlines():
        key = line.split()
        r, seed, n = map(int, key[:3])
        values = list(map(float, key[3:]))
        assert (r, seed, n) in PLAN and seed not in records and len(values) == 70
        # L=2 is not measured at rho=1.
        assert r != 1 or not any(values[38:])
        records[seed] = values
    assert len(records) == len(PLAN)
    return records


def summary(records, r):
    n = 16*BLOCKS[r]
    cols = [sum(z) for z in zip(*(records[s] for rho,s,_ in PLAN if r == rho))]
    stats = []
    for i, (total, sq) in enumerate(zip(cols[::2], cols[1::2])):
        width = 2 if i >= 3 and (i-3) % 4 == 2 else 1
        mean = total/n
        var = (sq-n*mean**2)/(n-1)
        assert 0 <= var <= n/(n-1)*(width/2)**2
        w = sqrt(2*var*LOG/n)+7*width*LOG/(3*(n-1))
        stats.append((mean, w))
    return stats


def display(p, delta=False):
    m, w = p
    return f"{100*m+(0 if delta else 50):8.4f} ± {100*w:.4f}"


def report(raw, alt):
    count, max_shift = 0, 0
    for r in BLOCKS:
        stats = summary(raw, r)
        stable = summary(alt, r)
        n = BLOCKS[r]*16
        occupied = 1-exp(-32*pi*.02**2*r)
        assert abs(occupied-stats[1][0]) < 6*sqrt(occupied*(1-occupied)/n)+.001
        ceiling = .5+.5*occupied*(1-exp(-r))
        print(f"\nrho={r}  n={n}  receiver points {display(stats[0])}%")
        print(f"disc occupancy {stats[1][0]:.6f} (geometric {occupied:.6f}), "
              f"success ceiling {100*ceiling:.4f}%")
        print("L  gain   noise   full (%)         outside (%)       difference (pp)    ties (%)")
        count += 1
        for i in range(3, 19 if r == 1 else 35, 4):
            j = (i-3)//4
            noisy = j % 2
            name = "broad" if j % 4 >= 2 else "discs"
            a, b, diff, nonzero = stats[i:i+4]
            print(f"{1+j//4}  {name}    {noisy}   {display(a)}  {display(b)}  "
                  f"{display(diff, True)}     {100*(1-nonzero[0]):6.2f}")
            assert abs(a[0]-b[0]-diff[0]) < 1e-12
            assert a[0]+a[1] < .05 and b[0]+b[1] < .05
            if noisy:
                assert stats[i:i+4] == stable[i:i+4]
            else:
                for k in (i, i+1):
                    max_shift = max(max_shift, abs(stats[k][0]-stable[k][0]))
            count += 3
    assert count == 63
    print(f"\n{count} simultaneous intervals. Largest absolute shift in accuracy "
          f"on stable replay {max_shift*100:.7f} pp.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", type=Path)
    ap.add_argument("--jobs", type=int, default=4)
    opts = ap.parse_args()
    if opts.run:
        replay(opts.run.resolve(), opts.jobs)
    directory = opts.run or HERE
    datasets = []
    for filename in ("sign_blocks.txt", "sign_stable.txt"):
        dataset = load(directory/filename)
        if opts.run:
            print(filename, "matches archive:", dataset == load(HERE/filename))
        datasets.append(dataset)
    report(*datasets)
