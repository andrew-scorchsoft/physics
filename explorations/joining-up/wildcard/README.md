# The unexpected link: positivity plus supersymmetry limits the space of vacua

**Short answer.** One link survived. Two facts, each known on its own, together turn several string-theory conjectures into theorems for one special class of theories: those with the most supersymmetry, in ten and nine flat dimensions. It does not meet the bar for a breakthrough. No specialist has checked it, and no referee has read the proofs.

## The two facts

- **Probabilities add up to one.** This makes the first correction to graviton scattering, E, positive in every vacuum (R89 here; published for these dimensions in 2612.37743).
- **Maximal supersymmetry** makes E obey a Laplace equation on the space of vacua (R40 here; proved by Green and Sethi).

A positive function that obeys this equation has very little freedom. The size of E sets the energy where gravity as we know it breaks down, the cutoff. A bigger E means a lower cutoff.

## What follows

Full assumptions are in `PROOF.md`. String theory is not assumed.

| Claim | Label |
|---|---|
| The space of vacua (D = 10, IIB type) cannot be closed up. It must go on for ever | PROVED, given the assumptions |
| From every vacuum there is a direction in which the cutoff falls exponentially, at a rate of at least 1/sqrt(72) per unit distance | PROVED, given the assumptions |
| The cutoff never changes faster than 1/sqrt(D-2), anywhere, in D = 10 and D = 9. This was a conjecture with evidence from examples | PROVED, given the assumptions |
| If the space has finite area, E is a positive mix of Eisenstein series. With SL(2,Z) duality it is string theory's function times one number. Before, this needed an assumption about growth | PROVED, given the assumptions |
| If gravitons' own loops are also under control at low energy, E has a floor above zero, and every far limit falls at exactly the string rate | PROVED only with that extra assumption; the newest and least checked step |
| In IIA type theories, one far limit must look like a string and the other like an extra dimension | Conditional on an equation we took from 2506.03253 |

`scripts/verify.py` checks the bounds on the actual string coefficient, on 600 random solutions, and on planted failures. All pass. The bounds are tight: 1.4966 against 1.5 in D = 10, and 0.37791 against 0.37796 in D = 9.

## Who would use it

People working on the distance conjecture, which says very distant vacua always bring in light particles. The closest paper (2506.03253) has to assume the exponential form, and says an independent reason for it would help motivate the conjecture. This offers one, for the cutoff. It predicts nothing we could observe, because our world does not have this much supersymmetry.

## Weakest points

1. It is about the cutoff, defined from E. It does not prove that a tower of light particles appears.
2. It covers only the most symmetric theories, where string theory is already the only known example.
3. The floor on E relies on an assumption about low-energy loops.

## What this leaves open

- Does the same argument work with 16 supercharges, where the space of vacua is richer and the equations have sources?
- Can unitarity alone show the space of vacua has finite area? That would remove the last big assumption behind the string rate.
- Can the floor on E be proved with a number?
- Does a small cutoff force a tower of light particles, using the same dispersion relation?

Other links tried are in `DEAD-ENDS.md`. Prior work is in `PRIOR-WORK.md`.
