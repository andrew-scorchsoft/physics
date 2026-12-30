"""P69 independent dense test of BRIDGE-FREEZE.md. Run with Python and NumPy.

Two distinguishable particles use the full ordered product. The extra n
basis states are molecular states, one per vertex. Energies omit the
constant 10 for both pair and separated sectors.
"""
import numpy as np


def device(length, swapped):
    n = 20 + length
    matrix = np.zeros((n, n), dtype=int)

    def join(i, j):
        matrix[i, j] = matrix[j, i] = 1

    for core in (0, 10):
        for i, j in [(0, 1), (2, 3), (7, 8)]:
            join(core + i, core + j)
        for i, neighbours in enumerate([(0, 3), (0, 3), (0, 2), (0, 1),
                                         (1, 2), (0, 1)], start=4):
            for j in range(4):
                if (j in neighbours) ^ (swapped ^ (core == 10)):
                    join(core + i, core + j)
    path = [5, *range(20, n), 15]
    for i, j in zip(path, path[1:]):
        join(i, j)
    return matrix


def walk_rank(matrix, ports, prime=101):
    """Rank mod 101 gives a lower bound over Q by the minor criterion."""
    n = len(matrix)
    columns = [ports]
    for _ in range(n - 1):
        columns.append((matrix @ columns[-1]) % prime)
    walks = np.hstack(columns)
    rank = 0
    for column in walks.T:
        choices = np.flatnonzero(column[rank:])
        if not len(choices):
            continue
        pivot = rank + choices[0]
        walks[[rank, pivot]] = walks[[pivot, rank]]
        walks[rank] = walks[rank] * pow(int(column[rank]), -1, prime) % prime
        walks[rank + 1:] = (walks[rank + 1:] -
                            column[rank + 1:, None] * walks[rank]) % prime
        rank += 1
    return rank


def single(matrix, ports):
    hop = -matrix / 4
    energy, basis = np.linalg.eigh(hop)
    # For the separated ground state each independent copy contributes once.
    charge = 2 * (ports[:, 0] @ basis[:, 0])**2
    coupled = hop - .02 * np.diag(ports[:, 0])
    values, states = np.linalg.eigh(coupled)
    projection = ports.T @ states
    # Either bare gap just multiplies both kernels by the same phase.
    kernel = (projection * np.exp(-3j * values)) @ projection.T
    return 2 * energy[0], charge, kernel


def pair(matrix, marker):
    n = len(matrix)
    identity = np.eye(n)
    hop = -matrix / 4
    h = np.zeros((n*n + n, n*n + n))
    h[:n*n, :n*n] = np.kron(hop, identity) + np.kron(identity, hop)
    contact = np.arange(n) * (n + 1)
    molecule = n*n + np.arange(n)
    h[contact, contact] = -2
    h[contact, molecule] = h[molecule, contact] = 1
    # Construct the label counts independently at each site.
    counts = np.vstack([np.repeat(identity, n, axis=0) + np.tile(identity, (n, 1)),
                        2 * identity])
    values, states = np.linalg.eigh(h)
    weights = states[:, 0]**2
    charge = weights @ counts[:, marker]
    uniform = weights @ counts.sum(axis=1)
    step = 1e-6
    response = np.diag(step * counts[:, marker])
    derivative = (np.linalg.eigvalsh(h + response)[0] -
                  np.linalg.eigvalsh(h - response)[0]) / (2 * step)
    gap = values[1] - values[0]
    print(f"  E={values[0]:.13f} gap={gap:.12g} Q={charge:.13f} "
          f"centred={derivative:.12f} uniform={uniform:.14f}")
    assert abs(derivative - charge) < 1e-6
    assert abs(uniform - 2) < 1e-9
    assert gap > 1e-5
    return values[0], charge


def check(length):
    n = 20 + length
    left, right = (device(length, swap) for swap in (False, True))
    ports = np.eye(n, dtype=int)[:, [4, 14]]
    # Twice the simultaneous switches. Integer products certify every time
    # and source strength because this orthogonal map fixes both ports.
    twice = 2 * np.eye(n, dtype=int)
    for start in (0, 10):
        twice[start:start+4, start:start+4] = 1 - 2 * np.eye(4, dtype=int)
    assert np.array_equal(twice.T @ twice, 4 * np.eye(n, dtype=int))
    assert np.array_equal(twice @ ports, 2 * ports)
    assert np.array_equal(twice @ left, right @ twice)
    ranks = [walk_rank(m, ports) for m in (left, right)]
    print(f"interior={length} ranks mod 101={ranks}")
    assert ranks == [n, n]
    es, qs, kernel = single(left, ports)
    er, qr, other = single(right, ports)
    diff = np.max(abs(kernel - other))
    print(f"  separated E={es:.13f} Q={qs:.13f} |dQ|={abs(qs-qr):.3g} "
          f"kernel max error={diff:.3g}")
    assert max(abs(es - er), abs(qs - qr), diff) < 1e-9
    # Reversing the bridge and exchanging the cores moves A to B.
    reflection = [*range(10, 20), *range(10), *range(n-1, 19, -1)]
    assert np.array_equal(left[np.ix_(reflection, reflection)], right)
    el, ql = pair(left, 4)
    eb, qb = pair(right, 4)
    em, qm = pair(right, 14)
    binding = es - el
    rival = er - eb
    print(f"  B={binding:.13f} |dB|={abs(binding-rival):.3g} "
          f"Q_L-Q_R={ql-qb:.13f} transported error={abs(ql-qm):.3g}")
    assert max(abs(em - el), abs(qm - ql)) < 1e-9
    assert abs(binding - rival) < 1e-9 and min(binding, rival) > .5
    assert ql - qb > .005


if __name__ == "__main__":
    for length in (2, 4):
        check(length)
