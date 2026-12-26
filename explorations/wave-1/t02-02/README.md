# T02-02: is a tree-level string possible in eleven dimensions?

## The question

String theory has a dial, the coupling. Turn it down and particles scatter by simple "tree-level" rules. M-theory, the eleven-dimensional theory, is said to have no such dial. Can that be proved from consistency alone, without assuming strings?

## The answer

**Yes, for theories with maximal supersymmetry. PROVED, using published results listed below. No outside specialist has checked it.**

The test that decides it is six particles, not five. Supersymmetry ties the strength of one correction to gravity (called D^4R^4) to how that strength changes when the theory's constants change. Strings pass because they have a dilaton, a field that sets the coupling. Eleven dimensions has no such field, so the correction must vanish. Virasoro-Shapiro, the string's four-graviton amplitude, needs it to be non-zero.

## Exact claims

| | Claim | Status |
| --- | --- | --- |
| 1 | In a tree-level theory with 32 supercharges and 11D Lorentz symmetry, the D^4R^4 coefficient g2 is zero. So Virasoro-Shapiro has no six-point extension in 11D. | PROVED, given the published inputs in [PROOF.md](PROOF.md) |
| 2 | If the usual dispersion relation also holds at t = 0, no tree-level completion of 11D supergravity exists at all. | PROVED under that extra assumption |
| 3 | In any dimension D from 4 up, suppose a maximally supersymmetric tree-level theory's scalars act only through one mass scale M, with g0 and g2 non-zero. Then M varies at the rate 1/sqrt(D-2) in Planck units, exactly a string's rate, and kappa^2 g3 = g0^2/2. In 11D there is no scalar to vary, so this fails. | PROVED, same inputs |
| 4 | Five points do not rule out 11D. We construct a consistent five-point amplitude. | PROVED for poles up to string level 40 |
| 5 | The entry's hope that five-point factorisation is enough. | FALSE, by claim 4 |

The mismatch in claim 1 is a clean number: supersymmetry requires (20/9) g2 = 0.

## How to check it

Run `python scripts/verify.py` (under a minute or so; needs numpy and scipy).

- `laplace.py`: the six-point obstruction, in exact fractions.
- `supervertex.py`: the uniqueness lemma behind it, in exact arithmetic modulo a prime. It accepts a planted solution, rejects a corrupted one, and recovers the published counts.
- `fivepoint.py`: the five-point construction, and exact signs of the 11D residues to level 40.

A check we did not build in: the same method predicts kappa^2 g3 = (3/10) g0^2 in 11D. The published M-theory numbers give exactly 3/10.

## Limits

- It needs all 32 supercharges, flat space and exact 11D Lorentz symmetry.
- It says nothing against M-theory. It says M-theory cannot be a weakly coupled tree-level theory. Loop effects are outside the argument.
- Lemma 2 uses the known string amplitude as one worked example to fix a number (-60). That number then holds for every theory.
- Claim 3 assumes one mass scale. A theory whose mass ratios change with its scalars could escape it.
- What would change our mind: a singlet six-point vertex with 12 derivatives, or an error in how the torus volume enters.

For unification, this is a constraint, not a unified theory. Under these assumptions, weakly coupled gravity with maximal supersymmetry must have a dilaton-like field, and that is why ten dimensions allows it and eleven does not.

## Closest earlier work (searched and opened 2026-12-26)

- **Binder, Chester and Pufu, [1808.10554](https://arxiv.org/abs/1808.10554).** The abstract says "Supersymmetry allows a D4R4 interaction in M-theory", and section 1 calls it "consistent with 11d supersymmetry". Our claim 1 says it fails at six points. In fairness, their discussion there is about the four-graviton amplitude, where the statement is right. They derive its absence from ABJM theory.
- **Wang and Yin, [1505.05861](https://arxiv.org/abs/1505.05861).** Section 4.4 lifts the four-point D^4R^4 vertex to 11D. Section 5.5 gives the Laplace equation argument in 5D and below. We did not find them combining the two.
- **Beisert and others, [1009.1643](https://arxiv.org/abs/1009.1643).** The uniqueness lemma and the soft-scalar test, aimed at counterterms.
- **Green, Russo and Vanhove, [1001.2535](https://arxiv.org/abs/1001.2535).** The eigenvalues. **Green and Vanhove, [hep-th/0510027](https://arxiv.org/abs/hep-th/0510027)** note that D^4R^4 is absent in 11D, from explicit coefficients rather than from supersymmetry alone.
- **Berman and others, [2607.14230](https://arxiv.org/abs/2607.14230).** Six-point constraints with string-like symmetry. They get kappa^2 g3 = g0^2/2 from "peculiar parity", and suggest M-theory as a future direction. Claim 3 gets the same relation from a different assumption.
- **Aoufia, Castellano and Ibanez, [2506.03253](https://arxiv.org/abs/2506.03253).** Laplace equations and decay rates, mainly from R^4. We found no use of the D^4R^4 equation to fix the rate.
- **Bars, [hep-th/9503228](https://arxiv.org/abs/hep-th/9503228).** The first massive string level fits an 11D multiplet; higher levels need extra states.

Searches covered: 11D D^4R^4 and supersymmetry, tree-level completion of 11D supergravity, weak coupling and M-theory, multi-particle bootstrap, species scale and Laplace equations. A search that finds nothing doesn't make a result new.

See [LOG.md](LOG.md) and [DEAD-ENDS.md](DEAD-ENDS.md).
