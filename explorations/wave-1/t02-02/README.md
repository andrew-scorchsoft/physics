# T02-02: is a tree-level string possible in eleven dimensions?

## The question

String theory has a dial, the coupling. Turn it down and particles scatter by simple "tree-level" rules. M-theory, the eleven-dimensional theory, is said to have no such dial. Can that be shown from consistency alone, without assuming strings?

## The answer

**A string-like theory cannot work in eleven dimensions, but the main reason was already published in 2010.** Supersymmetry forbids one particular correction to gravity in eleven dimensions. The string's scattering formula needs that correction, so it cannot belong to an eleven-dimensional theory of this kind.

That rules out the string's formula. To rule out *every* weakly coupled theory in eleven dimensions we need one more assumption, stated in claim 2.

The original idea was that five colliding particles would already show the problem. That is **false**. The problem first shows up with six.

In more detail: supersymmetry ties the strength of the correction, called D^4R^4, to how that strength changes when the theory's constants change. Ten-dimensional strings pass because they have a dilaton, a field that sets the coupling. Eleven dimensions has no such field, so the correction must vanish. Virasoro-Shapiro, the string's four-graviton amplitude, needs it to be non-zero.

No outside specialist has checked this work. A second AI agent refereed it: [REFEREE.md](REFEREE.md).

## Exact claims

All claims assume flat space, all 32 supercharges, exactly one massless multiplet, and a gap between the massless and the massive particles.

| | Claim | Status |
| --- | --- | --- |
| 1a | With 11D Lorentz symmetry, the D^4R^4 coefficient g2 is zero. | KNOWN: Bossard, Howe and Stelle, 1009.0743 (2010) |
| 1b | So no 11D tree-level theory has the Virasoro-Shapiro four-graviton amplitude. | One-line consequence of 1a. PROVED, but not a new theorem |
| 2 | If the usual dispersion relation also holds at t = 0, no tree-level completion of 11D supergravity exists at all, once massive states couple to two gravitons. | PROVED only under that extra assumption |
| 3 | In D dimensions, 4 <= D <= 11, suppose the scalars act only through one mass scale M, with g0 and g2 non-zero. Then M varies at the rate 1/sqrt(D-2) in Planck units, a string's rate, and kappa^2 g3 = g0^2/2. In 11D there is no scalar to vary, so this fails. | PROVED, using published inputs |
| 4 | Five points do not rule out 11D. A five-point amplitude with full 11D symmetry and the string's poles can be built. | PROVED for every level where the 11D partial waves are strictly positive, which is checked exactly to level 200 |
| 5 | The entry's hope that five-point factorisation is enough. | FALSE, by claim 4 |

The mismatch in claim 1 is a clean number: supersymmetry requires (20/9) g2 = 0. Proofs and inputs are in [PROOF.md](PROOF.md).

## How to check it

Run `python scripts/verify.py` (about a minute; needs numpy, scipy and mpmath).

- `laplace.py`: the six-point obstruction, in exact fractions, with the two constants also worked out without strings.
- `supervertex.py`: the uniqueness lemma behind it, in exact arithmetic modulo a prime. It accepts a planted solution, rejects a corrupted one, and recovers the published counts.
- `fivepoint.py`: the five-point construction, and exact signs of the 11D residues to level 40.
- `regularity.py`: at levels 1 to 3, the string's five-point residues have the form the construction needs.

The referee's own scripts are in `scripts/referee/`, about 30 seconds each at most. `residue_signs.py` there does the exact check to level 200.

One comparison we did not build in: the same method predicts kappa^2 g3 = (3/10) g0^2 in 11D, and the published M-theory numbers give exactly 3/10.

## Limits

- Claim 1 excludes only theories with g2 not equal to zero. "No weakly coupled theory at all" is claim 2 and rests on its extra assumption.
- Nothing here counts against M-theory, which has no D^4R^4 term. Claim 1a holds for M-theory with loops included, because no loop or R^4 effect has the right number of derivatives to compete.
- Claim 3 is a uniqueness statement. Strings solve the equations by construction, and the result is that nothing else does. The rate needs no string input. The g3 relation does.
- Claim 3 assumes one mass scale. A theory whose mass ratios change with its scalars could escape it.
- Extra massless particles, or masses that pile up at zero, would also escape.
- What would change our mind: a singlet six-point vertex with 12 derivatives, or an error in how the torus volume enters.

For unification, this is a constraint, not a unified theory.

## Closest earlier work (searched and opened 2026-12-26)

- **Bossard, Howe and Stelle, [1009.0743](https://arxiv.org/abs/1009.0743), section 2.** The decisive earlier paper. It uses the same torus reduction, the same uniqueness argument and (Laplacian + 60) f = 0. It concludes that "there are no invariants of types ∂^4R^4 or ∂^6R^4 in eleven dimensions, although the higher-order supersymmetrisation of the R^4 invariant could involve a ∂^6R^4 term." We missed it at first; the referee found it. In fairness to our version, the paper is about counterterms and does not mention tree-level strings, Virasoro-Shapiro or five points.
- **Chester, Pufu and Yin, [1804.00949](https://arxiv.org/abs/1804.00949), section 1.** Says D^4R^4 "is known to be absent by comparison with type II string scattering amplitudes and supersymmetry renormalization properties".
- **Binder, Chester and Pufu, [1808.10554](https://arxiv.org/abs/1808.10554).** The abstract says "Supersymmetry allows a D4R4 interaction in M-theory". That is right for four gravitons, which is what they discuss. The 2010 paper shows it fails beyond that. They derive its absence from ABJM theory.
- **Ibanez, [2604.27835](https://arxiv.org/abs/2604.27835), section 2, and Aoufia, Castellano and Ibanez, [2506.03253](https://arxiv.org/abs/2506.03253).** The closest work to claim 3. In type IIB they get the string's rate from the R^4 equation, as one of two solutions, and they use such equations in 8 to 10 dimensions. So the link between these equations and the string's rate is KNOWN. We add the D^4R^4 equation, which leaves one solution. We found no use of that equation for this purpose.
- **Wang and Yin, [1505.05861](https://arxiv.org/abs/1505.05861).** Section 4.4 lifts the four-point D^4R^4 vertex to 11D. Section 5.5 gives the Laplace equation argument in 5D and below.
- **Beisert and others, [1009.1643](https://arxiv.org/abs/1009.1643).** The uniqueness lemma and the soft-scalar test.
- **Green, Russo and Vanhove, [1001.2535](https://arxiv.org/abs/1001.2535).** The eigenvalues. **Green and Vanhove, [hep-th/0510027](https://arxiv.org/abs/hep-th/0510027)** find no D^4R^4 in 11D, from explicit coefficients.
- **Berman and others, [2607.14230](https://arxiv.org/abs/2607.14230).** Get kappa^2 g3 = g0^2/2 from "peculiar parity", a different assumption from claim 3.
- **Bars, [hep-th/9503228](https://arxiv.org/abs/hep-th/9503228).** The first massive string level fits an 11D multiplet; higher levels need extra states.

We found no earlier example of claims 2, 3 and 4 in the form given. Searches on 2026-12-26 covered: 11D D^4R^4 and supersymmetry, tree-level completion of 11D supergravity, weak coupling and M-theory, multi-particle bootstrap, and species scale with Laplace equations. A search that finds nothing doesn't make a result new.

See [LOG.md](LOG.md) and [DEAD-ENDS.md](DEAD-ENDS.md).
