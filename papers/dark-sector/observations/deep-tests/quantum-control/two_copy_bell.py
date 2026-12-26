"""All-trials Bell test for two copies of a four-mode pair superposition."""
import cmath
import csv
import json
import math
from collections import defaultdict
from functools import lru_cache
from itertools import product
from pathlib import Path

from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
ANGLES = (0, math.pi / 2), (math.pi / 4, -math.pi / 4)


def beamsplitter(n1, n2, angle):
    """Balanced copy-rail mixer for one of two opposite particle momenta."""
    phase = cmath.exp(1j * angle)
    scale = 1 / math.sqrt(2)
    if n1 and n2:
        return [((2, 0), phase * scale), ((0, 2), -phase * scale)]
    if n1:
        return [((1, 0), scale), ((0, 1), scale)]
    if n2:
        return [((1, 0), phase * scale), ((0, 1), -phase * scale)]
    return [((0, 0), 1)]


def output_prob(alpha, beta, phases):
    # True output populations in (A+, A-, B+, B-), each with two mixer ports.
    vector = defaultdict(complex)
    for wing1, wing2 in product((0, 1), repeat=2):
        amplitude = (-cmath.exp(1j * phases[0]) if wing1 else 1) * (
            -cmath.exp(1j * phases[1]) if wing2 else 1) / 2
        local = [beamsplitter(wing1 == wing, wing2 == wing, angle)
                 for wing, angle in ((0, alpha), (0, 0), (1, beta), (1, 0))]
        for terms in product(*local):
            ports = tuple(n for pair, _ in terms for n in pair)
            vector[ports] += amplitude * math.prod(a for _, a in terms)
    probs = {key: abs(value)**2 for key, value in vector.items()}
    assert abs(sum(probs.values()) - 1) < 1e-13
    return probs


@lru_cache(maxsize=50000)
def local_score(occupancy, eta, port_flip):
    """Sum all count records, assigning +1 to every nonlogical record."""
    average = 0
    for counts in product(*(range(n + 1) for n in occupancy)):
        prob = math.prod(math.comb(n, d) * eta**d * (1-eta)**(n-d)
                         for n, d in zip(occupancy, counts))
        score = 1
        if sum(counts[:2]) == 1 and sum(counts[2:]) == 1:
            score = (counts[0]-counts[1]) * (counts[2]-counts[3]) * (1-2*port_flip)**2
        average += prob * score
    return average


def finite_chsh(eta, phases=(0, 0), port_flip=0):
    value = 0
    for i, alpha in enumerate(ANGLES[0]):
        for j, beta in enumerate(ANGLES[1]):
            probs = output_prob(alpha, beta, phases)
            corr = sum(p * local_score(key[:4], eta, port_flip) * local_score(key[4:], eta, port_flip)
                       for key, p in probs.items())
            value += corr * (-1 if i == j == 1 else 1)
    return value


def analytic(eta, vis=1, port_flip=0):
    return (math.sqrt(2) * eta**4 * vis * (1-2*port_flip)**4
            + (1-eta**2)**2 + 1-4*eta**2*(1-eta)**2)


def main():
    deterministic = [a0*b0+a0*b1+a1*b0-a1*b1 for a0, a1, b0, b1 in product((-1,1), repeat=4)]
    assert max(deterministic) == 2 and min(deterministic) == -2
    rows = []
    for eta, phase, flip in product((0, .2, .85, .9, .92, .95, .98, 1.),
                                     (0, .37, math.pi/2), (0, .02)):
        answer = finite_chsh(eta, phases=(1.12, 1.12+phase), port_flip=flip)
        predicted = analytic(eta, math.cos(phase), flip)
        assert abs(answer-predicted) < 2e-14
        rows.append(dict(eta=eta, relative_phase=phase, port_flip=flip,
                         enumerated_S=answer, formula_S=predicted))
    with (HERE / 'bell-grid.csv').open('w', newline='') as target:
        writer = csv.DictWriter(target, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    eta = .95
    vis = (2 - analytic(eta,0))/(math.sqrt(2)*eta**4)
    results = {
        'local_deterministic_ceiling': max(deterministic),
        'enumerated_cases': len(rows),
        'max_formula_error': max(abs(r['enumerated_S'] - r['formula_S']) for r in rows),
        'ideal_chsh': finite_chsh(1),
        'minimum_efficiency_ideal_visibility': brentq(lambda e:analytic(e)-2,.8,1),
        'at_eta_095_S': finite_chsh(eta),
        'at_eta_095_minimum_visibility': vis,
        'at_eta_095_gaussian_relative_phase_sigma_ceiling_rad': math.sqrt(-2*math.log(vis)),
        'at_eta_095_per_setting_TV_tolerance': (finite_chsh(eta)-2)/8,
        'at_eta_095_setting_independent_contamination_tolerance': (finite_chsh(eta)-2)/2,
        'at_eta1_independent_port_flip_ceiling': (1-2**(-1/8))/2,
        'at_eta_02_S_for_our_protocol': finite_chsh(.2),
    }
    rendered=json.dumps(results,indent=2)+'\n'
    (HERE / 'bell-results.json').write_text(rendered)
    print(rendered,end='')


if __name__ == '__main__':
    main()
