"""P32 finite learner test. Run with --full to include the exhaustive grid."""

import argparse
from typing import NamedTuple


class State(NamedTuple):
    own: int
    peer: int
    calibration: int


def predict(model, inputs, d):
    """Bits are numbered from the least significant end."""
    previous = output = 0
    for i in range(d):
        current = (model >> i) & 1
        output |= (current ^ (previous & (inputs >> i))) << i
        previous = current
    return output


def learn(inputs, labels, d):
    previous = model = 0
    for i in range(d):
        previous = ((labels >> i) & 1) ^ (previous & (inputs >> i))
        model |= previous << i
    return model


def damaged(word, d, double_first=False):
    """Three physical copies per lane. The extra flip is in copy 1 of lane 0."""
    triples = []
    for i in range(d):
        copies = [(word >> i) & 1] * 3
        copies[i % 3] ^= 1
        if double_first and i == 0:
            copies[1] ^= 1
        triples.append(tuple(copies))
    return tuple(triples)


def decode(block):
    return sum((sum(copies) >= 2) << i for i, copies in enumerate(block))


def forecast(calibration, swap):
    return calibration ^ swap


def alarm(checking_model, public_query, received, d):
    return predict(checking_model, public_query, d) != received


# The environment owns the labels, connectors, query and scoreboard.
def label(rule, inputs):
    return rule ^ ((rule << 1) & inputs)


def sensor(live, selected, inputs):
    return inputs & ~(live ^ selected)


def prepare(d, previous, rules, queries, connectors, double):
    mask = (1 << d) - 1
    training = tuple(((x << 1) & mask) | (x >> (d - 1)) for x in queries)
    attempts = tuple(predict(old, t, d) for old, t in zip(previous, training))
    labels = tuple(label(m, t) for m, t in zip(rules, training))
    misses = tuple(a != y for a, y in zip(attempts, labels))
    blocks = []
    for bank in (0, 1):
        peer = 1 - bank
        example = mask ^ training[peer]
        own = learn(training[bank], labels[bank], d)
        check = learn(example, label(rules[peer], example), d)
        pilot = sensor(connectors[bank], mask, mask)
        blocks.append((damaged(own, d, double and bank == 0),
                       damaged(check, d), damaged(pilot, d)))
    # Only the blocks go to the decoder. Misses go to the scoreboard.
    return blocks, misses


def epoch(d, m, x, swap, previous, control, show=False):
    mask = (1 << d) - 1
    rules, queries = (m, m ^ mask), (x, x ^ mask)
    connectors = tuple(r ^ q for r, q in zip(rules, queries))
    blocks, misses = prepare(d, previous, rules, queries, connectors,
                             control == 'majority')
    states = tuple(State(*map(decode, bank)) for bank in blocks)
    routes = tuple(forecast(state.calibration, swap) for state in states)
    live = tuple(g ^ swap for g in connectors)
    readings = tuple(sensor(g, route, q) for g, route, q in zip(live, routes, queries))
    commits = tuple(predict(state.own, read, d) for state, read in zip(states, readings))

    # No checker receives the true query or the peer's message until both commit.
    sent = (commits[0] ^ int(control == 'wire'), commits[1])
    alarms = tuple(alarm(states[b].peer, queries[1-b], sent[1-b], d) for b in (0, 1))

    # Score the routes even if selecting a dead connector would return the right bit.
    truth = tuple(label(r, q) for r, q in zip(rules, queries))
    difference = commits[0] ^ truth[0]
    a_matches = bool(difference & 1) if control == 'majority' else difference == 0
    if (routes != live or commits[1] != truth[1] or not a_matches
            or alarms != (False, control != 'bounded') or not all(misses)):
        raise AssertionError((d, m, x, swap, previous, control, misses, routes,
                              live, commits, truth, sent, alarms))
    if show:
        print(f'{control:8} m={rules} x={queries} swap={swap} prior={previous} '
              f'misses={tuple(map(int, misses))} live forecast={routes} '
              f'commit={commits} sent={sent} alarms={tuple(map(int, alarms))}')
    return tuple(state.own for state in states)


def run(full):
    for control in ('bounded', 'wire', 'majority'):
        previous = (0, 0)
        for m, x, swap in ((1, 2, 0), (3, 1, 3)):
            previous = epoch(2, m, x, swap, previous, control, show=True)
        if full:
            total = 0
            for d in (1, 2, 4, 7):
                mask = (1 << d) - 1
                count = 0
                for m in range(mask + 1):
                    for x in range(mask + 1):
                        for swap in (0, mask):
                            epoch(d, m, x, swap, (mask ^ m, m), control)
                            count += 1
                print(f'{control:8} d={d} grid passed={count}')
                total += count
            print(f'{control:8} passed {total} grid trials and one two-epoch trace')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full', action='store_true', help='also run every grid trial')
    run(parser.parse_args().full)
