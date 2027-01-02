# Blind lower-disk calculation (independent calculator)

Status: NUMERICAL. Nothing outside this folder and the primary sources was opened.

## Operator ordering (literal, used for F and for N_ref)

    F     = int dt dlam ds < B_t D(.) Y(.) X_0 B_lam B_s [ X(u) V Y_A W ] mu X(p) >
    N_ref = int dt         < B_t D(.) Y(.) X_0 J(z1) O(x1)            mu X(p) >   (conformal factors f_A'(z1) f_A'(x1))

D and mu are odd, Y, JO and B_s V Y W-with-b_0 are even, so word 2 is the same string with the positions of D and Y
exchanged. B[v] is a fermionic letter with {B[v],c(z)}=v(z), {B[v],dc(z)}=v'(z); for D, v'=d_t log f_D'(0).
On the fill X Y -> 1/4. Vertical terms replace B X(moving) by xi(end)-xi(start) at the place of B.
bc and eta-xi correlators are determinants (engine.py). Spin/twist phases: Y stands to the left of the spin fields,
(y-z)^-1, matching (a-z)^+1 in e^{2phi}(a); with (z-y)^-1 one gets X.Y=-1/4, contradicting the stated rule.

Matter pair (derived; 4 twisted + 6 untwisted directions), A=(a-z)(p-x)+(p-z)(a-x), B=(a-x)(p-r)+(p-x)(a-r),
C=(a-z)(p-r)+(p-z)(a-r):

    <(-1/2 e^phi G)(a) (-1/2 e^phi G)(p) ...> = -(1/4) [A B + 3 C (a-x)(p-x)]/(a-p)^4 * prod_Y (a-Y)^2 (p-Y)^2

The minus sign is fixed by closure: with it d Omega=0 to 1e-9..1e-13, with a plus sign it fails at order one.

The collar X_0 (circle about u) is X(u): X is regular at V, Y, W. The propagator X_0 is *not* X(f_A(0)) on the collars,
because X(a)X(u) has a double pole; the headline uses the literal circle |w|=0.42 outside all constituents ("ring").
"centre" is the simplification X_0 -> X(f_A(0)); the two differ only in the collar and vertical parts.

## Results (ring = literal X_0; resolution ring_hi, agreeing with ring_lo to 1e-9)

Half chain = V at z=g(iq/6), ... through the upper half plane. The mirror equals minus its complex conjugate
(asserted numerically), so the full chain is 2i Im(half).

| | word 1 | word 2 |
|---|---|---|
| half chain | -0.0106330954 - 0.0001637071 i | -0.0331867759 - 0.0036109479 i |
| **F (full chain)** | **-3.2741422e-4 i** | **-7.22189576e-3 i** |
| N_ref (z1=0.3i, x1=0.1) | -0.1390520725 - 0.2656393678 i | 0.0279849388 - 1.2637203836 i |
| F/N_ref | 9.674566e-4 + 5.064266e-4 i | 5.711988e-3 - 1.264913e-4 i |
| level-zero limit of (z1-x1) N_ref | 0.1067 | 0.332 |
| F: fill | -2.6949156e-4 i | -7.29214390e-3 i |
| F: collars | -5.616483e-5 i | +6.001945e-5 i |
| F: verticals | -1.757834e-6 i | +1.0228683e-5 i |
| left-neck coefficient, half chain | -0.0081728171 - 0.0001596383 i | same (1e-12) |
| left-neck coefficient, full chain | -3.1927657e-4 i | same |
| left-neck coefficient, N_ref | -0.0718542626 - 0.2578300013 i | same |

F1-F2 = +6.89448154e-3 i (full); half chain +0.0225536805 + 0.0034472408 i.
Right neck: no pole (coefficient < 1e-14). For J(z1)O(x1), (z1-x1) times the left coefficient tends to 1/12 = 0.083333 as z1,x1->0.

If X_0 is replaced by X(f_A(0)) also on the collars ("centre"): F1=-3.2942192e-4 i, F2=-7.21316594e-3 i,
F1-F2=6.88374402e-3 i, coefficient -3.1910170e-4 i. N_ref and the fill are unchanged.

By region (full chain), word 1 / word 2, in units of i:
left +5.12145e-5 / -7.13806e-5; join L -1.84344e-6 / -1.30600e-6; compact -3.775548e-4 / -7.1395370e-3;
join R +2.8724e-8 / +1.035255e-5; right +7.40801e-7 / -2.0024697e-5.

## Chart facts checked
- In b_i the index is zero based: (+,-,+,-) delta(1-2t)/(1-2t0). Then all four maps match at both joins to 2e-15;
  the opposite sign fails (5e-2).
- b_0 kills level zero: the lambda integrand is finite as lambda->0 (checks.py).

## Scripts
fixtures.py (closure in ten directions including log-radius of D and PCO positions, SL(2), X.Y->1/4, pole order, both vertical signs),
chart.py (join test), checks.py (velocities against finite differences, frame independence), nref.py,
integrate.py TAG Nt Nlam Ns Nq Nring Np ring|centre, summary.py (output in summary.txt).
Runs: `centre_hi 28 14 16 14 1 32 centre` (20 s), `ring_lo 14 10 10 8 32 24 ring` (4 min on a shared machine),
`ring_hi 24 12 14 12 32 24 ring` (8 min); `12 8 8 6 24 24 ring` takes 30 s and already gives 5 digits.

## Doubts
1. Ring or centre for the propagator X_0: 0.6% in F1, 0.12% in F2. They differ by a Q-exact term, which has boundary contributions.
2. F is off shell and depends on the chosen chain (R, collar geometry) and p averages; no invariance is claimed.
   The translation part of the fill (x from -t_A to t_A) is the larger half-chain piece.
3. Full-chain F1 is a strong cancellation between fill pieces (A, B, C of order 7e-3), still good to about 1e-9 absolute.
4. The relative sign of the fill and the collar depends on the convention (y-z)^-1, fixed here by X.Y=+1/4.
5. The mirror sign was used as prescribed; if it were a plus sign the full result would be 2 Re(half) instead.
