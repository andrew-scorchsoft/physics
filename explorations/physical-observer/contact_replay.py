"""Independent finite checks for CONTACT, MASKS, ACTION and the pointer fixture.
Run with Python 3.10+ and assertions on. Only the standard library is used.
These are checks of stated identities, not fitted forecasts or physical data.
OpenAI Codex, 29 December 2026.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import comb

if not __debug__:
    raise RuntimeError('Assertions required')


def balanced(m):
    rows = [tuple(1 if j in subset else -1 for j in range(m))
            for subset in combinations(range(m), m // 2)]
    assert len(rows) == comb(m, m // 2)
    check_masks(rows)
    print(f'M={m}  all {len(rows)} balanced lists, moments, pulse and effect OK')


def check_masks(rows):
    # After removing the input phases, each occupied-site amplitude is
    # (cos a - i z_i sin a)/sqrt(M). Keep the coefficient of i sin a cos a
    # separately so no approximations of square roots are needed.
    m, nr = len(rows[0]), len(rows)
    pairs = list(product(range(m), repeat=2))
    moments = {}
    assert all(sum(z) == 0 for z in rows)
    for i, j in pairs:
        assert sum(z[i] for z in rows) == 0
        assert sum(z[j] - z[i] for z in rows) == 0
        moments[i, j] = F(sum(z[i] * z[j] for z in rows), nr)
        assert moments[i, j] == (1 if i == j else F(-1, m-1))
    # x=cos^2 of the available angle, before stopping the actual contact.
    for x in (F(1), F(3, 4), F(1, 2), F(1, m), F(1, 2*m), F(0)):
        used = max(x, F(1, m))
        g = max(F(0), (m * x - 1) / (m - 1))
        rho = {(i, j): (used + (1 - used) * moments[i, j]) / m for i, j in pairs}
        assert all(rho[i,j] == (1 if i == j else g) * F(1,m) for i,j in pairs)
        # Explicitly contract against E=P+b(I-P) and eI, respectively.
        for e in (F(1, m), F(1, 2), F(3, 4), F(1)):
            b = (m*e - 1)/(m-1)
            assert 0 <= b <= 1 and b + (1-b)/m == e
            score = sum(rho[i,j] * (b*(i == j)+(1-b)/m) for i,j in pairs)
            alt = sum(e*rho[i,i] for i in range(m))
            assert score == e+(1-e)*g == max(alt, b+(1-b)*x)
            if e < 1:
                assert (1-score)*(m-1)/(m*(1-e)) == 1-used
    # Failure control. Continuing to pi/2 puts the state in the complement.
    assert sum(moments.values()) == 0


def fresh(m, k, copy=False):
    # Common denominator 8^n for the amplitudes on pointer outcome strings.
    # A fresh "1" introduces sqrt(63), so store its exponent. Distinct occupied
    # sites act on disjoint banks of K pointers. A copied first outcome
    # writes the same bit twice without changing the amplitude.
    n = 1 if copy else k
    marks = []
    for i in range(m):
        state = {}
        for outcomes in product((0,1), repeat=n):
            record = outcomes*2 if copy else outcomes
            string = tuple(i*k+j for j,bit in enumerate(record) if bit)
            state[string] = sum(outcomes)
        marks.append(state)
    total = 0
    den = 64**n
    for i,j in product(range(m), repeat=2):
        t = 0
        for s in marks[i].keys() & marks[j].keys():
            power = marks[i][s] + marks[j][s]
            assert power % 2 == 0
            t += 63**(power//2)
        assert t == (den if i == j else 1)
        total += t
    direct = F(sum(63**p for s,p in marks[0].items() if s), den)
    assert direct == 1-F(1, 64**n)
    # The packet and the rank-one no-hit test each contribute a factor 1/M.
    miss = F(total, den*m*m)
    assert miss == F(1,m)+(1-F(1,m))*F(1,64**n)
    if m == 64:
        # Full calibrated hit bound. At 128 the projector has e=1/128.
        assert 1-miss == F(63,64)*direct
    return miss, direct


def walsh(m):
    rows = [tuple((-1)**((i&s).bit_count()) for i in range(m)) for s in range(m)]
    # At partial angles the zero tag and any other tag have unequal means
    # without the extra global sign. Check both this obstruction and its fix.
    asym = sum(z[0]-z[1] for z in rows[1:])
    assert asym == m
    signed = rows[1:] + [tuple(-v for v in z) for z in rows[1:]]
    assert all(sum(z)==0 for z in signed) and all(sum(col)==0 for col in zip(*signed))
    if m <= 8:
        check_masks(signed)
    else:
        assert all(sum(z[i]*z[j] for z in signed)==-2
                   for i,j in combinations(range(m),2))
    gram = [[sum(i*j for i,j in zip(a,b)) for b in rows] for a in rows]
    assert all(gram[i][j] == m*(i==j) for i,j in product(range(m), repeat=2))
    # The blind projector is the sum of |w_s,w_s><w_s,w_s|. Each nonzero
    # entry in a Gram column has magnitude M. Retain unnormalised integers.
    supp = [{s: v for s,v in enumerate(col) if v} for col in gram]
    joint = {}
    for i,j in product(range(m), repeat=2):
        joint[i,j] = sum((supp[i][s]*supp[j][s])**2
                         for s in supp[i].keys() & supp[j].keys())
    tied = F(sum(joint[i,i] for i in range(m)), m**5)
    independent = F(sum(joint.values()), m**6)
    assert tied == 1 and independent == F(1,m)
    assert all(F(sum(gram[0][s]**2*rows[s][i]**2 for s in range(m)),m**3)
               == F(1,m) for i in range(m))
    correct = (1-F(1,m))**2
    if m == 128:
        assert correct >= F(63,64)
    print(f'M={m}  Walsh miss tied={tied} independent={independent} '
          f'named correct={correct} unsigned moment difference={F(asym,m-1)}')


def quadratic(m):
    q = 1 << (2*m*m).bit_length()
    assert q > 2*m*m
    def label(i,j):
        return ((i+j)%q, (i*i+j*j)%q)
    tags = {(i%q, i*i%q) for i in range(m)}
    unique = {label(i,j) for i,j in combinations_with_replacement(range(m),2)}
    assert len(tags) == m and len(unique) == m*(m+1)//2
    # Direct class counts for the flat Walsh projector. A blind vector is
    # constant on XOR classes. Summing a pair character over the random seed
    # removes all cross-terms except those with both residues equal.
    counts = Counter((i^j, label(i,j)) for i,j in product(range(m),repeat=2))
    assert Counter(counts.values()) == {1:m, 2:m*(m-1)//2}
    miss = F(sum(v*v for v in counts.values()), m**3)
    assert miss == F(2*m-1,m*m) < F(2,m)
    print(f'M={m}  quadratic Q={q}  {len(unique)} distinct unordered pairs '
          f'including repeats, flat Walsh blind miss={miss}')


def majorana(j, x):
    # (destination basis state, exponent of i). Operators are real symmetric,
    # so transposition for a single right multiplication leaves them unchanged.
    phase = 2*((x & ((1 << j)-1)).bit_count() % 2)
    return x ^ (1 << j), phase


def endpoint(h):
    d = 1 << h
    # Matrix basis columns for both factors, exact exponents modulo four.
    # exp(-i pi G_j Gamma_j/2) = -i G_j Gamma_j on a basis vector.
    def pulse(j, state):
        x,a,p = state
        y,u = majorana(j,x)
        b,v = majorana(j,a)
        return y,b,(p+u+v-1)%4
    for j,l in combinations(range(h),2):
        for x,a in product(range(d),repeat=2):
            z = x,a,0
            assert pulse(j,pulse(l,z)) == pulse(l,pulse(j,z))
    # The product Gamma_0 ... Gamma_{h-1} gives X Z^(h-1-j) on qubit j.
    # Use |X+> and |Y+> on even and odd Z powers respectively. Ignore the
    # common 1/sqrt(d) normalization, and keep every amplitude phase.
    aux = [sum((a>>j)&1 for j in range(h) if (h-1-j)%2) % 4 for a in range(d)]
    lam = (-(h//2))%4
    assert (2*lam)%4 == (h*(h-1))%4
    corr = (lam-h)%4
    # Target Y as a right multiplication by the matrix product in reverse
    # order. Compute it independently on the bra of a dyad.
    def right(x):
        p = 0
        for j in reversed(range(h)):
            x,q = majorana(j,x)
            p += q
        return x,p%4
    actual, target = {}, {}
    for x,a,c in product(range(d),range(d),range(2)):
        # Keep an orthogonal reference for every control and programme input.
        # Equality of these pure joint states checks all input coherences.
        y,b,p = x,a,aux[a]
        expected,phase = x,0
        if c:
            for j in range(h):  # commuting product in the opposite order
                y,b,p = pulse(j,(y,b,p))
            expected,phase = right(x)
            assert y == expected and (p - aux[b] - phase) % 4 == corr
            p = (p-corr)%4
        actual[x,c,y,b] = p
        target[x,c,expected,a] = (phase+aux[a])%4
    assert len(actual)==2*d*d and actual == target
    # The vacuum expectation of the unscaled interaction vanishes. Distinct
    # terms flip distinct programme states. Contract their sum explicitly.
    combined = {}
    for a,j in product(range(d),range(h)):
        y,b,p = pulse(j,(0,a,aux[a]))
        re, im = combined.get((y,b),(0,0))
        u,v = ((1,0),(0,1),(-1,0),(0,-1))[(p+1)%4]
        combined[y,b] = re+u, im+v
    assert all(y != 0 for y,_ in combined)
    assert sum(re*re+im*im for re,im in combined.values()) == d*h
    print(f'h={h}  lambda=i^{lam}  uncorrected phase=i^{corr}  '
          f'{len(actual)} joint amplitudes OK, variance/J_tot^2={F(1,h)}')


if __name__ == '__main__':
    print('Exact finite checks, no fitted parameters')
    for m in range(2,11,2):
        balanced(m)
    for m in (64,128):
        scores = [fresh(m,k) for k in (0,1,2)]
        copied = fresh(m,2,True)
        assert copied == scores[1] and copied != scores[2]
        for k,(miss,hit) in enumerate(scores):
            print(f'M={m}  fresh K={k}  downstream miss={miss}  direct OR hit={hit}')
        print(f'M={m}  copied pair downstream miss={copied[0]}')
    for m in (2,4,8,128):
        walsh(m)
    quadratic(128)
    for h in range(1,7):
        endpoint(h)
    print('PASS. Finite operator and probability identities only.')
