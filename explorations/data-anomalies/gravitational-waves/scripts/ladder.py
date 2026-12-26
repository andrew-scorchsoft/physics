"""Extra tests on the pattern of masses, added after the main list turned up a repeat.
Masses are the plain released medians, with no population weighting, so nothing we fitted can create a peak."""
import numpy as np
from scipy import stats

LN = np.log


def smooth_redraws(l, rng, n, h=.3):
    m, s = l.mean(), l.std()
    return [m + (rng.choice(l, len(l)) - m + h * s * rng.normal(size=len(l))) / np.sqrt(1 + h * h) for _ in range(n)]


def harmonic(l, ratio, first):
    """+1 if every event sits on a rung first*ratio^k, -1 if every event sits half way between."""
    return np.mean(np.cos(2 * np.pi * (l - LN(first)) / LN(ratio)))


def middle_rung(l, lo, mid, hi):
    """Are there more events in the middle window than a smooth dip between two hills allows?
    lo-mid and mid-hi are the flanks. In a dip the middle can't be denser than its flanks together."""
    a, b, c, d = LN(lo), LN(mid[0]), LN(mid[1]), LN(hi)
    k, s = np.sum((l > b) & (l <= c)), np.sum((l > a) & (l <= b)) + np.sum((l > c) & (l <= d))
    p0 = (c - b) / (d - a)
    return int(k), int(s), p0, stats.binom.sf(k - 1, k + s, p0)


def half_rungs(l, centres, w=.1):
    return sum(np.sum(abs(l - LN(c)) < w) for c in centres)
