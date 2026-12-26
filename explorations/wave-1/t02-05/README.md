# Does half the supersymmetry still force the open string?

Idea T02-05, explored, refereed and settled on 2026-12-26.

## The short answer

**No, not with the published condition.** Recent papers show that if a theory of gluons (the particles behind the strong force) has the most supersymmetry possible, plus one rule about six-particle collisions, then string theory's formula for four-gluon collisions is close to forced on you. We asked what happens with half that supersymmetry. The same rule then fixes *nothing* about four-gluon collisions. Every number that was pinned down becomes free.

**The main caveat.** The rule is applied to one particular six-particle collision. With full supersymmetry, that automatically covers all the similar ones. With half, it doesn't. If you demand the rule for *every* six-scalar collision, some of the freedom goes away, and we don't yet know whether all of it does.

## Why

With eight supercharges (half of the maximum sixteen) there is a recipe for adding any four-gluon interaction you like while keeping the symmetry exact. Each new interaction needs four particles from the gluon's family. The six-particle collision used in the published rule either has no room for that, or has room only in a way that can't break the rule.

## Exact claims

1. **PROVED** ([PROOF.md](PROOF.md), Theorem 1). Planar tree level, four dimensions, N=4 particle content and two-derivative action, reflection symmetry, and eight supercharges carrying any two of the four supersymmetry labels. The condition is parity of the amplitude Z1, as in arXiv 2601.11705 eq. (1.8): no Levi-Civita term. The two four-gluon functions can then be any real polynomials or formal series (the alternating one symmetric), consistently at every multiplicity. At the order Tr D^4F^4, where sixteen supercharges leave no freedom, five coefficients are free.
2. **PROVED** (Corollaries 2 and 2b). Two non-string amplitudes meet the four-point assumptions of the 2026 uniqueness theorem and have a low-energy completion with eight supercharges and parity of Z1. One has infinitely many spins at a single mass. The other is an average of two Veneziano functions with different tensions, with finitely many spins at each mass. So that theorem doesn't carry over.
3. **PROVED** (Proposition 2). If *all* six-scalar amplitudes must be free of Levi-Civita terms, the two four-gluon functions must be equal and symmetric. The five free numbers drop to at most two.
4. **PROVED** (Proposition 3). With the gluon family alone, at six points, even that stronger condition does not give g²a20 = (2/5)a00² or g²a21 = (1/10)a00².
5. **KNOWN**, reproduced here: those two relations, and a31 = 2a30 - a10a00 (g=1), with sixteen supercharges.

Claims 1 and 2 rely on textbook off-shell N=2 superspace, which we use and don't re-derive. Claim 4 doesn't use it.

## How to check it

`python scripts/verify.py` takes about 10 seconds and uses exact arithmetic. It first recovers the published relations, so it can detect them when they are there. It then checks the counting behind claim 1 for all six choices of supercharges, the closed-form amplitude in claim 4, the double-pole factor in claim 3 and the numbers in claim 2. It checks steps of the proofs. It is not a substitute for them.

`python scripts/n4.py 4` repeats the published calculation one order further (under a minute). `python scripts/n2.py` is the unfinished test below. `python scripts/referee/referee_check.py` is the referee's separate check, which shares no code with ours. The full report is in [REFEREE.md](REFEREE.md), and our response is in [LOG.md](LOG.md).

## Limits

- **Open:** the stronger condition (all six-scalar amplitudes) *with* matter included. It forces the N=4 form of the four-gluon function. Whether it also forces the N=4 values is not known. If it does, claim 1 stays true but means much less.
- These are low-energy, planar, tree-level statements. We haven't built a complete high-energy theory for any example, and massive particles might impose conditions of their own.
- The count of five assumes reflection symmetry. Without it the count is six.
- Supercharges that mix the four labels, and twelve supercharges, are not covered.

## What it means

The recent low-energy route to "string theory is inevitable" leans heavily on maximal supersymmetry. With half as much, the low-energy tree-level symmetry rules, factorisation and parity of Z1 do not single out the string, even when combined with the four-point assumptions of the uniqueness theorem. A proof would need something more, such as the stronger parity condition or input from massive particles. This doesn't count against string theory. It shows which assumption was doing the work.

## Closest earlier work

We found no earlier example of claims 1 to 4. Searched on 2026-12-26: web search and arXiv listing queries for N=2, N=3 or eight supercharges with six-point supersymmetry, scalar parity, Veneziano, half-maximal supersymmetry and N=2 superspace higher-derivative terms. The referee also checked the titles of all 35 papers INSPIRE lists as citing 2601.11705, and opened the likely ones. Semantic Scholar was rate-limited and not used. A search that finds nothing doesn't prove a result is new, and an expert could have written claim 1 quickly.

- [2601.11705v3](https://arxiv.org/abs/2601.11705), Elvang, Herderschee, Morales: the sixteen-supercharge relations. Section 3.4.3 says N=4 is "significantly more restrictive than N = 1 or N = 2 SUSY", supported by a four-point N=1 example. **In fairness**, that points to our answer. What we add is a proof at all orders and multiplicities, with the parity condition in place.
- [1505.07093v2](https://arxiv.org/abs/1505.07093), Chen, Huang, Wen, section 2.1: asks "what conclusions one can draw with reduced supersymmetry" and writes down local N=1 and N=2 terms for F^n that N=4 forbids. This is the same mechanism in abelian theories, without the planar six-scalar condition.
- [2612.39162v1](https://arxiv.org/abs/2612.39162), Huang, Wan, Wang, Zhou, 23 December 2026: says "A natural question is whether such uniqueness extends to theories with less supersymmetry", then treats N=4 gauge theory with gravity, which still has sixteen supercharges. [2610.12318v1](https://arxiv.org/abs/2610.12318), Chiang, Huang, Weng, studies the same setting (we read its abstract and introduction only).
- [2610.10712v2](https://arxiv.org/abs/2610.10712), Sung: completions at every multiplicity with sixteen supercharges. It states the condition as "parity of all-scalar amplitudes". That is the stronger version here.
- [2610.02124v1](https://arxiv.org/abs/2610.02124), Huang, Wan, Wang, Zhou: all-order proof with sixteen. It says its result "motivates a search for analogous projections in theories with less supersymmetry". Theorem 1 says that parity of Z1 alone gives none with eight.
- [2609.29919v2](https://arxiv.org/abs/2609.29919), Sung: the uniqueness theorem whose four-point assumptions we use in claim 2 (section 2.4).
- [2609.25025v2](https://arxiv.org/abs/2609.25025), Sheng: monodromy from the same conditions, also N=4 only (abstract and a text search for reduced supersymmetry).
- [hep-th/0005265](https://arxiv.org/abs/hep-th/0005265), Ketov: non-abelian N=2 superspace actions. Its eqs. (33)-(34) are the constraints we use.

**What would change our mind:** an error in the claim that full N=2 superspace integrals of Tr(W W Wbar Wbar) with derivatives are invariant and unconstrained, or a diagram for Z1 that contains such a vertex and a Levi-Civita term. A proof that the stronger condition with matter restores g²a20 = (2/5)a00² would leave claim 1 true but change what it means.
