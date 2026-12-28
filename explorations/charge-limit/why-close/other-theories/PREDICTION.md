# Predictions for arXiv:1901.11096, written before reading its results, figures or captions
Read so far: the abstract is known in outline; Sec. 2, 3.1, the action of 3.3, Sec. 4.1 (actions, bounds, profile n=8,
Delta_1=Delta_2=2). Also seen, in an earlier note in this folder tree: "finds the match with a dilaton, alpha < 1". So NOT
fully blind: I know the match is reported for alpha<1 and that something is different or untested above it. No numbers seen.

w* = 1/sqrt(1+alpha^2), P = A_t/N, W = P e^{-alpha phi}, phi = 0 at the edge.

## A. Rule as the brief states it ("naive")
A1. Extremal dilaton lump hovers at W = w*, curvatures sum to 3 for V=-6, so a charged scalar binds at q = Delta sqrt(1+alpha^2),
    a little below or equal, for every alpha and every profile.

## B. What I think the rule really gives for a scalar that does NOT couple to phi ("corrected")
Box phi = alpha e^{-2 alpha phi}|grad A|^2/N^2 >= 0 and phi=0 at the edge, so phi < 0 everywhere inside (maximum principle).
The scalar feels P, not W. At the lump P = w* e^{alpha phi0} with phi0<0 the local background dilaton. So
B1. q_crit/Delta = sqrt(1+alpha^2) e^{alpha|phi0|} > sqrt(1+alpha^2). Deviation grows from 0 as about alpha^2 at small alpha,
    and saturates as alpha -> infinity (since |phi0| ~ 1/alpha there).
B2. The trap sum for the uncoupled scalar is not 3 but 3 - (1-e^{-2 alpha phi}P^2)|grad ln N|^2 - 2 alpha grad phi.grad ln N,
    so the zero-point step has no fixed ceiling once alpha is of order 1.
B3. So the match should be good at small alpha, and get worse, with the needed charge ABOVE Delta sqrt(1+alpha^2), at alpha ~ 1 and more,
    IF the threshold is set by binding to an extremal dilaton lump.
B4. But an uncoupled scalar can also make a dilute lump by itself, for which q > Delta (no dilaton factor) is enough. If the final
    state is not lump-like at large alpha, the needed charge can fall BELOW the bound. The rule cannot tell which happens.

## C. Two Maxwell fields, same profile, amplitudes a1, a2 = |a|(cos t, sin t)
C1. Without scalars the solution is exactly the one-field solution with a = sqrt(a1^2+a2^2). So a_max is a circle of radius the one-field a_max.
C2. Field I starts to condense at q_I = q_onset(|a|)/cos t or /sin t, with q_onset the one-field curve. Equal amplitudes: sqrt2 larger.
C3. Safe for every direction t needs z1 cos t >= 1 or z2 sin t >= 1 for all t, which is exactly 1/z1^2+1/z2^2 <= 1, the convex hull bound.
C4. Two coexisting heavy clouds obey (1-K) Lap ln N = 3 - (1-K)|grad ln N|^2, K = 1/k1^2+1/k2^2, so they need K<1: same bound again.
C5. The match should be as close as the one-field match (slightly below as a grows), exact mapping for onset.
C6. In one fixed direction t the onset test (C3) is weaker than cos t/z1 + sin t/z2 <= 1. Pairs with onset but not the second should
    condense and still end.
Sun Dec 27 21:41:57 UTC 2026
