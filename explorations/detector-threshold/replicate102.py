"""Validate all D102 replication blocks, print intervals and optionally replay the draws."""

from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, getcontext
from itertools import product
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

getcontext().prec = 44
HERE = Path(__file__).resolve().parent
ARCHIVE = HERE / "replica102.txt"
REFERENCE = "6.1601583228529615e-06"
SEEDS = range(1021000, 1021064)
BLOCK = 128
RULES = ("octave", "count", "energy")
CELLS = list(product((4, 8, 16), ("0.0001", "0.01", "1"), (50, 75, 90), RULES))


def check_reference():
    """The frozen scalar is rounded to binary64 from the homogeneous reference draws."""
    seen = set()
    values = []
    for row in (HERE / "calibration102.txt").read_text().splitlines():
        seed, *norms = row.split()
        if int(seed) in seen or len(norms) != BLOCK:
            raise ValueError("Repeated calibration seed or wrong block size")
        seen.add(int(seed))
        values.extend(Decimal(x) for x in norms)
    if seen != set(range(1020000, 1020008)) or any(not x.is_finite() or x < 0 for x in values):
        raise ValueError("Invalid calibration file")
    values.sort()
    if float((values[511]+values[512])/2) != float(REFERENCE):
        raise ValueError("Unexpected homogeneous median")


def check_compression():
    """All integer and half-integer magnitudes through saturation in noise units."""
    for twice in range(4098):
        code = min((twice + 1)//2, 2047)
        octave = max(0, code.bit_length() - 2)
        comparisons = sum(twice >= 2*(1 << j) - 1 for j in range(2, 11))
        if comparisons != octave or (twice >= 7) != (code >= 4):
            raise ValueError("Nonuniform threshold code differs from planned quantiser")


def feasible(total, squares, ties):
    """Existence of BLOCK paired decisions with these three integer totals."""
    if not (0 <= ties <= 2*BLOCK and abs(total) <= squares <= 4*BLOCK):
        return False
    # Differences of +/-1 have exactly one tie, +/-2 have none.
    for ones in range(squares % 4, min(squares, ties, 2*BLOCK-ties) + 1, 4):
        twos = (squares - ones) // 4
        if (ties - ones) % 2 or (total - ones) % 2:
            continue
        if ones + twos + (ties - ones)//2 > BLOCK:
            continue
        if abs(total) <= ones + 2*twos and (ones or (2*twos - total) % 4 == 0):
            return True
    return False


def read(raw):
    blocks = {}
    for line in raw.splitlines():
        fields = line.split()
        if len(fields) != 3 + 3*len(CELLS):
            raise ValueError("Wrong number of readings in a seed block")
        seed, n = map(int, fields[:2])
        if seed not in SEEDS or seed in blocks or n != BLOCK or fields[2] != REFERENCE:
            raise ValueError(f"Unexpected or repeated seed, sample count or scale at {seed}")
        counts = iter(map(int, fields[3:]))
        blocks[seed] = {}
        for key in CELLS:
            trio = next(counts), next(counts), next(counts)
            if not feasible(*trio):
                raise ValueError(f"Impossible moments for {key} at {seed}")
            blocks[seed][key] = trio
    if set(blocks) != set(SEEDS):
        raise ValueError("Missing seed block")
    return blocks


def report(blocks):
    n = Decimal(len(SEEDS)*BLOCK)
    t = Decimal(4*len(CELLS)*100).ln()
    print("grid alpha contrast(%) rule correct(%) [lower,upper] ties(%)")
    for key in CELLS:
        s, q, ties = (Decimal(sum(col)) for col in zip(*(b[key] for b in blocks.values())))
        # d = d_plus - d_minus, a pair has mean success 1/2 + d/4.
        p = Decimal("0.5") + s/(4*n)
        var = (n*q - s*s)/(16*n*(n-1))
        radius = (2*t*var/n).sqrt() + 7*t/(3*(n-1))
        lo = max(0, (100*(p - radius)).quantize(Decimal("0.01"), rounding=ROUND_FLOOR))
        hi = min(100, (100*(p + radius)).quantize(Decimal("0.01"), rounding=ROUND_CEILING))
        print(*key, f"{100*p:.4f} [{lo:.2f},{hi:.2f}] {50*ties/n:.2f}")


def replay(jobs):
    """Recompile and run all fixed seeds, keeping the archive read-only."""
    with TemporaryDirectory() as tmp:
        binary = Path(tmp) / "replicate"
        run(["g++", "-O3", "-march=native", "-std=c++17", HERE / "replicate102.cpp",
             "-o", binary], check=True)

        def run_block(seed):
            return check_output([binary, REFERENCE, str(seed), "1"], text=True)

        with ThreadPoolExecutor(max_workers=jobs) as pool:
            return "".join(pool.map(run_block, SEEDS))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--replay", action="store_true", help="Recompile, rerun and compare all blocks")
    parser.add_argument("--jobs", choices=(1, 2, 3), type=int, default=1)
    parser.add_argument("--data", type=Path, default=ARCHIVE)
    args = parser.parse_args()
    check_reference()
    check_compression()
    blocks = read(args.data.read_text())
    if args.replay:
        if read(replay(args.jobs)) != blocks:
            raise RuntimeError("Replay differs. Check compiler, architecture and standard library.")
        print("Exact replay of all seed blocks")
    report(blocks)
