"""Check the sharper two-round design independently on all 3x3, 3x4 quarter turns.

Each setting is a pair of rows and columns. Use exact integer quarter turns.
"""
from itertools import product


def protocol(m, n, x):
    coords = list(product(range(1, m), range(1, n)))
    # First row and column are phase references.
    def phase(i, j):
        return x[(i-1)*(n-1)+j-1] if i*j else 0

    data = {}

    def read(i, k, j, l):
        assert i != k and j != l
        r = (*sorted((i,k)), *sorted((j,l)))
        angle = phase(i,j)+phase(k,l)-phase(i,l)-phase(k,j)
        data[r] = (1,0,-1,0)[angle % 4]
        return data[r]

    c = {(i,j): read(0,i,0,j) for i,j in coords}
    pivot = next((z for z in coords if c[z] == 0), None)
    if pivot is not None:
        a,b = pivot
        for i,j in coords:
            if (i,j) == pivot:
                continue
            if i == a or (j != b and c[i,b] == 0):
                read(0,i,j,b)
            elif j == b or c[a,j] == 0:
                read(i,a,0,j)
            else:
                read(i,a,j,b)
    return tuple(sorted(data.items()))


def check(m,n):
    d = (m-1)*(n-1)
    seen = {}
    worst = 0
    for x in product(range(4),repeat=d):
        y = protocol(m,n,x)
        canonical = min(x, tuple((-a)%4 for a in x))
        assert seen.setdefault(y,canonical) == canonical
        worst = max(worst,len(y))
    assert len(seen) == (4**d+2**d)//2
    assert worst == 2*d-1
    print(m,n,4**d,'tables',len(seen),'classes',worst,'settings')


if __name__ == '__main__':
    for shape in [(2,2),(2,5),(3,3),(3,4),(4,3)]:
        check(*shape)

