# Referee report on T17-28

Date: 2026-12-26. The referee is an AI agent who didn't do the work. No human specialist has checked this report.

## Verdict: holds, with fixes

The theorem is right under H1 to H3, read strictly. I tried to break it and couldn't. But one supporting section, "When H3 is guaranteed", is **false as written**, and I have an explicit helicity-two counterexample to it. The error matters because that section tells readers when the theorem applies. The fix takes one line. Two sentences also overstate the result, and one close paper is missing.

The second half of the claim, that "integrate the bulk tensor across the wall first" is not a valid general lemma, is also right. The author's example works only to first order in the coupling. I give an exact one below.

## What I tried before reading the proof

1. **Hide the energy at exactly parallel momenta.** The rotation argument says nothing there. The author had already found this and closed it.
2. **Play the box length against the box depth.** This one lands. See the next section.
3. **Compact or warped extra dimensions, and energy sitting on the wall.** All covered. Graviton zero modes on a compact or fixed warped space have no gauge-independent energy tensor, so H2 fails, as the author says.
4. **Known edge gravitons.** Zhang and Hu's quantum Hall droplet has helicity-two edge modes, but its edge isn't Lorentz invariant.
5. **A count of allowed matrix elements by a different route**, using two separate spinor phases. For helicity 0, 1/2, 1, 3/2, 2 it gives 6, 4, 1, 0, 0 for the energy tensor and 2, 1, 0, 0, 0 for a current. This agrees with the author exactly.

## What broke: a tied box isn't enough

PROOF.md says H3 holds if `H_R`, "with `L` tied to `R`", obeys a uniform bound and converges on a dense set. H3 as stated needs `R` and `L` to grow independently, and step 3 really uses that: it compares the box `(kappa R, L)` with the box `(R, L)`, which has a different shape.

**Counterexample (exact; the numbers are in `scripts/referee/referee_checks.py`, check R2).** Take one wall coordinate `y` and a free massless particle of any helicity, including two. Let `n` run over null directions `(1, unit vector)` and set

`T^{mu nu}(x,y) = k(y) int d^2n n^mu n^nu |phi0(n.x, n)|^2`, `T^{y nu} = 0`,

where `phi0(u,n) = int_0^infinity w dw a(wn) e^{iwu}` and `a` is the one-particle wavefunction. Read it as a quadratic form, normal ordered. Then:

- It's a genuine 4D tensor at every depth. The weights in `n` cancel, and the helicity phase drops out of `|phi0|^2`.
- It's conserved, because `n.n = 0`.
- Its matrix elements live only at parallel momenta, so step 2 doesn't touch it.
- By Parseval, `int du |phi0|^2` is `2 pi int w^2 |a|^2 dw`, which has the right power of energy. The price is a factor `R^2` from the box, because each piece is spread over a whole plane.
- Choose `k = -d^2/dy^2 (1+y^2)^{-1/2}`. Its integral is zero and it falls like `-2/|y|^3`, so the box of depth `L` finds a multiple of `1/L^2`.

The box total is therefore a constant times `(R/L)^2` times the true energy. With `L = R` and one overall constant it converges to the exact energy on every packet, and it is bounded by a constant times `H`. Both conditions of "When H3 is guaranteed" hold, yet the helicity is two.

It doesn't break the theorem. For `L/R = 1/2, 1, 2` the total is 4, 1 and 1/4 times the energy, so H3 fails when the box can change shape. In fairness, this tensor isn't a local quantum field. But locality isn't among the stated conditions, and the author says so.

## Line-by-line check

| Part | Finding |
|---|---|
| Step 1 | Correct. |
| Step 2 | Correct. The orbit is transitive for each `s > 0`, the stabiliser is a rotation, and the weight is `2h`. |
| Step 3, degrees | Correct. I rederived `d = w(a)+w(b)-2-|alpha| <= 0`, and `d = 2` for the energy. |
| Step 3, rescaling | Correct. `kappa^{1-d}` and unitarity check out, and `-1` is never among the powers `1-d >= 1`. It needs independent `R` and `L`. |
| Assumed bound on `N` | Harmless, and probably removable. If `H_{R,L}` converges for every pair of packets, a Banach-Steinhaus (Baire category) argument bounds the order on compact momentum sets. I sketched this but didn't write it out. |
| Charge version | Correct. |
| Scalar trap | The formula is right. Redoing it with exact massless kinematics gives the same logarithm (check R3, slope within 2% of -1). |
| `verify.py` | Runs in about a second, all pass. It tests what it says it tests. |

## Required fixes

1. **"When H3 is guaranteed".** Replace "with `L` tied to `R`" by bounds and convergence for `H_{R,L}` as `R` and `L` grow independently, or at least along `L = cR` for every `c` in an open interval, with one limit. Cite the counterexample above. If time smearing is kept, say that the smearing must be rescaled too, because H3 is stated at time zero.
2. **H3 and the headline.** Write "as `R` and `L` tend to infinity independently, whatever the shape of the box". "Adds up" alone lets a reader pick one shape, and then the statement is false.
3. **README, "zero energy density at every point and every depth".** Too strong. What vanishes is every matrix element between non-parallel momenta. My counterexample has non-zero energy density at almost every depth for a helicity-two packet. In PROOF.md, "in every state made of non-parallel momenta" should be "between packets whose momentum supports contain no parallel pair", since any packet overlaps itself.
4. **The false-lemma example.** Say that `phi^2 Phi` is a cubic coupling, unbounded below without extra terms, and that nothing keeps `phi` massless beyond this order. It shows what goes wrong but isn't a complete unitary theory. Add an exact example such as the one below.
5. **Cite Lorcé and Lowdon**, and record what is now known about Łopuszański's 1984 paper (both below).

## An exact failure of the naive lemma

Take a free 5D scalar `Phi` with potential `V(z) = (2z^2-1)/(1+z^2)^2`. This is `u''/u` for `u^2 = 1/(pi(1+z^2))`. The operator `-d^2/dz^2 + V` is non-negative, the bulk is gapless, and `u` is a normalisable massless edge mode. Add to the usual tensor

`v (d^M d^N - eta^{MN} box)( c(z) :Phi^2: )`, with `c(z) = pi(1+z^2)`.

The addition is local, conserved and a 4D tensor at each depth. Its 00 matrix element between edge states is `-2v|q|^2` at **every** depth, so the integral across the wall diverges for every non-zero `q`. This needs no perturbation theory. In fairness, an improvement term that grows with depth is artificial. The author's has constant coefficients, so the two examples complement each other.

## Earlier work

I opened the sources and checked the quotations.

- **Elvang and Polchinski, hep-th/0209104, conclusions.** The quotation is accurate. It is the headline, as a remark, in 2002. Calling that part KNOWN is right.
- **Betzios, Kiritsis and Niarchos, arXiv:2010.04729, sec. 8, item 7.** Accurate.
- **Nitti, arXiv:0801.4793.** It says the theorem "does not straightforwardly apply to our case". The word "reflects" comes from hep-th/0611344. LOG.md attributes it to both.
- **Lorcé and Lowdon, arXiv:2004.13057, introduction. Missing from the README, and the closest I found to step 3.** They write that "potential discontinuities can in fact occur when p' = p due to the distributional nature of the matrix elements", and that "by making the additional assumption that the corresponding QFT is a local theory, this argument can be made consistent", citing Łopuszański. So in ordinary 4D, locality is said to close the gap that the author closes with H3. In fairness, they report this rather than prove it, and there's no wall.
- **Łopuszański, "On charges of massless particles", J. Math. Phys. 25, 3503 (1984).** I couldn't open it: the publisher's page redirected. Loebbert's essay quotes it as saying "We complete the proof of the theorem, as that given by Weinberg and Witten it is inconclusive". So a 4D argument without continuity almost certainly exists already. The author is right not to claim that step as new.
- **Loebbert, Ann. Phys. 17, 803 (2008).** It also names Sudarshan, Phys. Rev. D 24, 1591 (1981) and Flato, Sternheimer and Fronsdal, Commun. Math. Phys. 90, 563 (1983) on the same continuity question. I didn't open either.
- **Jeong, arXiv:2304.14083, sec. 6.** Lists all covariant matrix elements for massless particles and recovers the theorem. No walls.

I also looked through INSPIRE's list of 56 papers citing Elvang and Polchinski (titles only), the first 60 of 83 matches for recent papers citing Weinberg and Witten (titles only), and web searches on branes, domain walls, defects and edge modes. I found no slice-by-slice wall theorem. That isn't evidence that none exists.

## What is new, as far as I can tell

The slice-by-slice argument for a wall with a gapless bulk, the clean statement of what "adds up" must mean, and the warning about the naive integral. It's a modest, useful lemma built on known parts. "PROVED under H1 to H3" is a fair label once fixes 1 and 2 are made. The registry claim itself, for every local unitary theory with a conserved tensor, is **not** proved, and the README says so.

## What would change my mind

A unitary model meeting H1, H2 and the strict form of H3 with helicity above 1, or an error in the degree count of step 3. On novelty, a paper stating the wall version with a proof.

To rerun my checks: `python scripts/referee/referee_checks.py` (about a second).
