# Does half the supersymmetry still force the open string?

Idea T02-05, first explored 2026-12-26.

## The question

Recent papers show that gluon theories with the most supersymmetry possible (sixteen supercharges) have very little freedom. Add a condition on six-particle scattering, and several numbers describing four-gluon scattering are fixed. With further assumptions about high energies, the open string's Veneziano amplitude is the only survivor. Does that still work with eight supercharges?

## Answer

**No.** With eight supercharges, the same particles and the same six-particle condition, *none* of the four-gluon numbers is fixed, at any order. The original idea claimed that at least one stays free. In fact they all do.

The reason is simple. With eight supercharges there is a recipe for adding any four-gluon interaction you like while keeping the symmetry exact. The new interactions need four particles from the gluon's family. The six-particle amplitude used in the published condition contains only two, placed so that the new interactions can never appear in it.

## Exact claims

1. **PROVED** ([PROOF.md](PROOF.md), Theorem 1). Planar tree level, four dimensions, N=4 particle content and two-derivative action, eight supercharges, scalar parity on Z1 as in arXiv 2601.11705 eq. (1.8). The two four-gluon functions can be any real polynomials or formal series (the alternating one symmetric), consistently at every multiplicity. At the order Tr D^4F^4, where sixteen supercharges leave no freedom, five coefficients are free.
2. **PROVED** (Corollary 2). A known non-string candidate, which exchanges every spin at a single mass, meets the four-point assumptions of the 2026 uniqueness theorem and has a consistent low-energy completion with eight supercharges. So that theorem fails with eight supercharges under otherwise the same assumptions.
3. **PROVED** (Proposition 2). If *all* six-scalar amplitudes must be free of Levi-Civita terms, the two four-gluon functions must be equal and symmetric. So the strongest version of the condition gives back the N=4 form, though not the N=4 values by this argument.
4. **PROVED** (Proposition 3). With the gluon family alone, even that strongest condition does not give g²a20 = (2/5)a00² or g²a21 = (1/10)a00² at six points.
5. **KNOWN**, reproduced here: those two relations, and a31 = 2a30 - a10a00 (g=1), with sixteen supercharges.

The proof of claim 1 relies on standard off-shell N=2 superspace. Claim 4 doesn't, and is an independent check that the relations fail.

## How to check it

`python scripts/verify.py` takes about 10 seconds and uses exact arithmetic modulo a prime. It first recovers the published relations, so it can detect them when they are there. It then checks the counting lemma, the closed-form amplitude in claim 4 and the double-pole factor in claim 3. `python scripts/n4.py 4` repeats the published calculation one order further (under a minute). `python scripts/n2.py` is the unfinished test below.

## Limits

- Low-energy, planar, tree-level statements. We haven't built a complete high-energy theory for any of the new examples, and massive particles might impose conditions of their own.
- **Open:** the strongest condition (all six-scalar amplitudes) *with* matter included. We know it forces the N=4 form. We don't know whether it also forces the N=4 values.
- Twelve supercharges are not covered.

## What it means

"String theory is inevitable" is, on this route, a statement about the most symmetric theories only. With half the symmetry or less, massless scattering alone can't single out the string, and any proof would need input from the massive particles. This doesn't count against string theory. It shows which assumption was doing the work.

## Closest earlier work

Searched on 2026-12-26 with web search and the arXiv listing, using: six-point supersymmetry with N=2 or eight supercharges, scalar parity and Veneziano, less or half-maximal supersymmetry bootstrap, N=2 superspace higher-derivative Born-Infeld.

- [2601.11705v3](https://arxiv.org/abs/2601.11705), Elvang, Herderschee, Morales: the sixteen-supercharge relations. Section 3.4.3 already says N=4 is "significantly more restrictive than N = 1 or N = 2 SUSY", supported by a four-point N=1 example. **In fairness**, they expected our answer. What we add is a proof at all orders and multiplicities, with the parity condition in place.
- [2610.02124v1](https://arxiv.org/abs/2610.02124), Huang, Wan, Wang, Zhou: all-order proof with sixteen. Section 5 says the result "motivates a search for analogous projections in theories with less supersymmetry". Theorem 1 says that for Z1 with eight there is none to find.
- [2609.29919v2](https://arxiv.org/abs/2609.29919), Sung: the uniqueness theorem whose four-point assumptions we use in claim 2 (section 2.4).
- [2609.25025v2](https://arxiv.org/abs/2609.25025), Sheng: monodromy from the same conditions, also N=4 only (abstract and a text search for reduced supersymmetry).
- [hep-th/0005265](https://arxiv.org/abs/hep-th/0005265), Ketov: non-abelian N=2 superspace actions; its eqs. (33)-(34) are the constraints we use.

None of these states claims 1 to 4. The ingredients are standard, so an expert could have written claim 1 quickly, and not finding it doesn't prove nobody has.

**What would change our mind:** an error in the claim that full N=2 superspace integrals of Tr(W W Wbar Wbar) with derivatives are invariant and unconstrained, or a diagram for Z1 that contains such a vertex.
