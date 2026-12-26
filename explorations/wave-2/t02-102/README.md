# T02-102: is every weakly coupled theory of eleven-dimensional gravity ruled out?

*26 December 2026. One AI agent did the work. A second AI agent [refereed it](REFEREE.md) line by line and wrote its own checks. All five main claims survived. After that we corrected a false sentence in the answer below, the case D = 4, some missing conditions and the credits. The reworded D = 4 condition hasn't been refereed again. **No specialist has checked any of this.***

## The question

String theory has a dial, the coupling. Turned down low, it becomes simple: particles scatter one exchange at a time ("tree level"). M-theory lives in eleven dimensions and is said to have no such dial. [Wave 1](../../wave-1/t02-02/README.md) could show this only by assuming good behaviour when particles pass without deflecting at all. Physicists call that the forward limit, t = 0. Can we drop the assumption?

## The answer

**Yes, with a caveat about how the high-energy condition is worded.** In plain words: if gravity in eleven dimensions had the maximum supersymmetry and a dial that made it simple and weak, it would need new heavy particles that show up when gravitons collide, and the rules forbid them. This supports the usual view that M-theory has no such dial. It says nothing about whether M-theory is true, and it isn't a statement about our world.

The step we add is this. If the amplitude is well behaved at high energy for tiny deflections, averaged over a small range of them, it's automatically well behaved at zero deflection. The proof is short and works for all masses and spins at once.

Put this together with a 2010 result by Bossard, Howe and Stelle, and no massive particle can couple to two gravitons in a tree-level theory with eleven-dimensional supergravity at low energy. Under the high-energy condition used in the literature, no such theory with gravity in it exists.

The caveat: if the condition is imposed separately at each non-zero deflection, with no averaging, the sum rule for g2 alone is *not* enough. We built positive couplings that slip through. Shutting them out takes two further conditions together: a stronger rule at each non-zero deflection (the "unsubtracted" relation, row B below), and a forward amplitude that grows no faster than some power of the energy, however large. It also uses the mass gap, which makes the low-energy expansion smooth at zero deflection. An earlier version said the power bound alone was enough. That's **FALSE**: one of our own families of couplings obeys it and still slips through.

The physics input (g2 = 0 in 11D) isn't ours, and the general idea of averaging over deflections isn't either.

## Exact claims

F is the four-graviton amplitude with its supersymmetry factor removed (the full amplitude is about s^4 F). M is the lightest massive state. "Smeared" means averaged over 0 < q < eps, where t = -q^2, with weight (1 - q/eps)^N q^(D-3) dq and N fixed in [PROOF.md](PROOF.md). In D = 4 the graviton pole must be subtracted from F before smearing, because its average is infinite there. The pole drops out of the sum rules exactly, so nothing is lost.

| | Claim | Status |
| --- | --- | --- |
| A | If the g2 sum rule holds smeared over arbitrarily small q, then sum rho/m^6 converges and equals g2. It needs only F/s^2 -> 0 (smeared). The same holds for every rule without a graviton pole. | PROVED |
| A' | The smeared kernel is non-negative for every spin and every m >= M once (eps/M)^2 <= 1/100 (D = 11). | PROVED, exact certificate |
| B | The unsubtracted relation at each small t < 0, unsmeared, absolutely convergent and locally bounded there, plus a forward amplitude bounded by some power of s, also gives g2 = sum rho/m^6. It uses the mass gap too, which makes the low-energy side of every rule analytic at t = 0. The power bound alone isn't enough. | PROVED |
| C | The g2 rule at each small t < 0, with positivity and a gap and nothing else, is enough. | FALSE, by explicit couplings |
| D | "F/s^2 -> 0" could be weakened to "F/s^2 bounded" at four points. | FALSE, by a one-line example |
| 1 | In 11D with 32 supercharges, one massless multiplet, a gap and the condition in A or B, no massive state couples to two gravitons. If also s^2 F -> 0 at some t < 0, Newton's constant is zero. | PROVED, given g2 = 0 |
| 1' | g2 = 0 in 11D. | KNOWN: 1009.0743, section 2 |
| 2 | For 4 <= D <= 11, take a tree-level theory with 32 supercharges, one massless multiplet, a mass gap, at least one massive state coupled to two gravitons, and F -> 0 (smeared). It can't have both g0 and g2 constant in Planck units. At least one mass or coupling must then depend on a scalar field. In D = 11 there are no scalar fields, so no such theory exists. | PROVED, given 1009.0743 |
| E | The unsmeared relation at each t < 0 is enough once full crossing symmetry is used, with no power bound. | Open. We neither proved it nor found an escape |

Proofs are in [PROOF.md](PROOF.md).

### Is our assumption weaker than the usual one?

**In power, yes, by four.** 2102.08951 (eq. 3.36) and 2406.12959 require s^2 F -> 0, which means the graviton amplitude grows more slowly than s^2. We need F/s^2 -> 0, which means more slowly than s^6. The last step, that gravity itself switches off, does use their stronger power.

**In kind, about the same.** Both papers state the condition at fixed t < 0, then integrate the sum rule over q down to q = 0. That uses the smeared form.

## Why it works

q is the straight-line distance between two points on a sphere of radius m/2, and the spin-J polynomial depends on the angle between them. Choose an averaging function that's "positive definite" in ordinary flat space. It stays so on every sphere drawn in that space, so its overlap with every spin at every mass is non-negative. Spin drops out before any estimate is needed.

The couplings that evade the unsmeared version sit evenly at ever larger distances. Their total is a spike at exactly t = 0, invisible at any t < 0.

## How to check it

Run `python scripts/verify.py` (about 30 seconds, needs only mpmath).

- `delta0.py`: exact fractions; the safe size of eps for D = 4 to 11.
- `functional.py`: 45-digit attack on the uniform bound, spins up to 420, independent of the proof. It catches two planted failures. `--long` goes to spin 1,200.
- `vs.py`: recovers the string's published g0 = 2 zeta(3) and g2 = zeta(5), and checks both sum rules at t = -0.1 and -0.5.
- `evader.py`: the couplings in claim C, in D = 4 and 11.
- `sharp.py`: the example in claim D, exactly.

## Limits

- Tree level only, flat space, all 32 supercharges, exactly one massless multiplet, a mass gap, and full 11D symmetry.
- Massive states that never couple to a pair of gravitons aren't excluded. They don't help four-graviton scattering.
- It says nothing against M-theory, which has no weak-coupling dial. It supports the usual view that it can't have one.
- The couplings in claim C satisfy one family of sum rules, not full crossing symmetry. They show a gap in an argument, not a possible theory.
- What would change our mind: an error in the 2010 input, or a mass and spin where the smeared kernel is negative.

For unification: a constraint, not a theory. It says that, under these assumptions, maximal supersymmetry and a weak-coupling dial can meet only in ten dimensions or fewer, and that at least one coupling or mass then depends on a field. It doesn't show that the dial itself is a field, because a theory could have a second, fixed parameter.

## Closest earlier work (searched and opened 2026-12-26)

- **Bossard, Howe and Stelle, [1009.0743](https://arxiv.org/abs/1009.0743), section 2.** g2 = 0 in 11D, and which dimensions allow constant coefficients (eqs 2.20 to 2.22). No tree-level completion or dispersion relation there.
- **Beisert and others, [1009.1643](https://arxiv.org/abs/1009.1643).** Supports that input. An explicit six-point amplitude in four dimensions gives the same equation, (Laplacian + 60) f = 0, for the D^4R^4 function.
- **Two papers that seem to disagree.** Binder, Chester and Pufu, [1808.10554](https://arxiv.org/abs/1808.10554), say in the abstract that "Supersymmetry allows a D^4R^4 interaction in M-theory". Wang and Yin, [1505.05861](https://arxiv.org/abs/1505.05861), section 4.4, lift the D^4R^4 vertex to 11D. Both are about four gravitons, and there they're right. The obstruction first appears with six particles, which neither checks in 11D. So they don't contradict g2 = 0. [Wave 1](../../wave-1/t02-02/README.md) has the details.
- **Häring and Zhiboedov, [2410.21499](https://arxiv.org/abs/2410.21499), sections 3.1 and 3.2, appendix C.** Closest in method. They smear with functions like q^a (q0 - q)^b, check positivity over spins (analytically at large spin), and derive a Tauberian theorem for the sum rule that *has* the graviton pole. We treat the rules without a pole, prove positivity for all spins and masses, and apply it to 11D.
- **Caron-Huot, Mazáč, Rastelli and Simmons-Duffin, [2102.08951](https://arxiv.org/abs/2102.08951).** Section 3.8 has the sum rules for maximal supergravity. Footnote 13 says "the forward limits u → 0 of spin-4 sum rules converge", without proof. Theorem A supplies one for the smeared form in this setting.
- **Berman and others, [2607.14230](https://arxiv.org/abs/2607.14230), section 6.1.** They "expect to obtain identical results using either forward limits or smearing techniques" and report a numerical test. They also note that g0 = 0 makes every other coefficient vanish. Their eq. 6.4 writes each g_2k as a positive sum over states. Set g2 = 0 there and every massive state goes at once. So with 1009.0743, claim 1 *with the forward limit assumed* is one line from print. What we add is removing that assumption. M-theory is left as future work there.
- **Albert, Knop and Rastelli, [2406.12959](https://arxiv.org/abs/2406.12959), section 3.** Forward rules g0 = <2>, g2 = <1/m^4>, in ten dimensions.
- **Caron-Huot, Li, Parra-Martinez and Simmons-Duffin, [2205.01495](https://arxiv.org/abs/2205.01495), appendix A.3.** Says rules above spin 2 have "no analogous problems" in the forward limit.
- **[A public preprint on GitHub](https://github.com/arhancanli/quantavane-tree-level-r4-bound)** on the 10D R^4 bound lists the forward limit among its assumptions.
- **Martin (1966)** on extending analyticity using positivity. We adapt this argument in Theorem B. We've seen only abstracts, not the papers.
- Also opened, with no 11D no-go found: [2202.08280](https://arxiv.org/abs/2202.08280), [2212.00151](https://arxiv.org/abs/2212.00151). Text-searched only: 2212.04975, 2606.09980, 2612.37743, 2612.29286, 2612.25096.

We found no earlier example of claims 1 or 2 in the form above, or of a proof of claim A for these sum rules. The referee's separate searches the same day found none either. Searches on 2026-12-26 (web and the arXiv listing) covered: tree-level completion of 11D supergravity, weak coupling and M-theory, vanishing D^4R^4 and positivity, forward limits and smeared sum rules, positive functionals for all spins, Martin's theorem, and positive definite functions on spheres. Claim 1 is two known-style steps joined together, so a specialist may well consider it folklore. The mathematics behind claim A (positive definite functions on spheres) is classical.

See [LOG.md](LOG.md) and [DEAD-ENDS.md](DEAD-ENDS.md).
