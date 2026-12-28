"""Check the recorded G10 tilings independently. With --replay, also rebuild in scratch."""
import argparse
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import shutil
import subprocess
import tarfile
import tempfile

SOURCE = Path(__file__).resolve().parents[2] / 'all-caps' / 'certificate'


def require(test, reason):
    if not test:
        raise ValueError(reason)


def tile(rects):
    """Exact signed corners determine a step function by cumulative sums."""
    marks = Counter()
    for left, right, bottom, top in rects:
        require(0 <= left < right <= 1 and 0 <= bottom < top <= 1, 'bad cell')
        for x, sx in [(left, 1), (right, -1)]:
            for y, sy in [(bottom, 1), (top, -1)]:
                marks[x, y] += sx * sy
    require(marks == Counter({(0, 0): 1, (1, 1): 1, (0, 1): -1, (1, 0): -1}),
            'gap or overlap')


def main_rows(folder, prefix='main', failed=0):
    rows = []
    for i in range(2):
        lines = (folder / 'run' / f'{prefix}{i}.txt').read_text().splitlines()
        require(lines[-1].startswith('DONE '), 'missing trailer')
        rows.extend(line.split() for line in lines[:-1])
    require(all(row[0] in {'OK', 'FAIL'} for row in rows), 'bad record')
    require(sum(row[0] == 'FAIL' for row in rows) == failed, 'unexpected failures')
    cells = []
    for row in rows:
        a, i, b, j = map(int, row[1:5])
        cells.append((F(i, 2**a), F(i + 1, 2**a), F(j, 2**b), F(j + 1, 2**b)))
    tile(cells)
    print(prefix, 'cells', len(rows), 'failures', failed)
    return rows


def archived_capd():
    groups = {"out": [], "out10": []}
    with tarfile.open(SOURCE / 'rebuild' / 'leaves.tar.gz') as archive:
        for entry in archive:
            if entry.isfile() and Path(entry.name).match('leaf_*.txt'):
                for line in archive.extractfile(entry):
                    row = line.decode().split()
                    require(row[0] == 'C', 'CAPD failure')
                    groups[Path(entry.name).parent.name].append(tuple(map(F, row[1:5])))
    for name, cells in groups.items():
        tile(cells)
        print('CAPD archive', name, 'cells', len(cells), '(geometry only)')


def replay(saved):
    with tempfile.TemporaryDirectory() as tmp:
        dest = Path(tmp) / 'certificate'
        shutil.copytree(SOURCE, dest, ignore=shutil.ignore_patterns('run', 'rebuild'))
        subprocess.run(['bash', 'run.sh'], cwd=dest, check=True)
        require(main_rows(dest) == saved, 'cell records changed since the archived run')
        main_rows(dest, 'ct30_')
        for tag, failed in [('neg33_', 42), ('neg8_', 899), ('negp_', 441)]:
            main_rows(dest, tag, failed)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replay', action='store_true')
    main = main_rows(SOURCE)
    archived_capd()
    if parser.parse_args().replay:
        replay(main)
