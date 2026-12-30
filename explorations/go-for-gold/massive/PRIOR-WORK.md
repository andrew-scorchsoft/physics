# Prior work on excluding a massive graviton coupled to a massless one

30 December 2026. Written by Claude, while drafting [Gravity 48](../../../papers/gravity/gravity-48). It replaces the short "Prior art" section of [BIMETRIC.md](BIMETRIC.md).

## Verdict

| Claim | Verdict |
| --- | --- |
| Sum rules with the graviton pole exclude flat-space bimetric theory below a fixed number of graviton masses | **NOT FOUND**. We found no earlier example |
| Massive gravity alone fails near 30 graviton masses | **KNOWN**: 2304.02550 |
| Off the line β₁ = β₃, new physics is needed near the graviton mass | **KNOWN**, from time delays: 1712.10020 |
| A lone massive spin-2 particle with gravity belongs in the "swampland" | **CONJECTURED** in print: 1811.07908, 2311.00022 |
| β₁ = β₃ gives amplitudes that grow no faster than s² | **NOT FOUND**, and it contradicts 2311.00022. See below |

## The closest papers

**[1712.10020](https://arxiv.org/abs/1712.10020)** (Bonifacio, Hinterbichler, Joyce, Rosen; opened). This is closer than the two time-delay papers BIMETRIC.md cites. It treats one massive and one massless spin-2 particle, and says forbidding time advances reduces "the two-parameter family of theories to a one-parameter sub-family", the one with a symmetry between the two metrics. That is our line β₁ = β₃. It leaves dispersion relations alone: with massless particles "these constraints become muddled due to ∼ 1/t singularities in the forward limit", so "it is difficult to extract any clean constraints". We exclude the line that survives there.

**[2609.10760](https://arxiv.org/abs/2609.10760)** (Herber, Flinckman, Hassan; opened) has all the tree amplitudes. Section 6: the "exact momentum dependence can similarly be used to derive dispersion relations and positivity bounds, although the massless t-channel pole requires particular care". They don't do it. INSPIRE lists no citations yet, so nobody seems to have picked it up.

**[2304.02550](https://arxiv.org/abs/2304.02550)** (Bellazzini, Isabella, Ricossa, Riva; opened) is the same idea without the massless graviton. Its bound is M ≤ 30m × (0.1/(−t/M²))^½.

**[2607.15507](https://arxiv.org/abs/2607.15507)** (de Rham; opened) argues that 2304.02550 can only be "rigorously justified for −4m² < t ≤ 0". The same objection applies to us. It must be in the abstract.

**[2311.17015](https://arxiv.org/abs/2311.17015)** (Chowdhury, Kumar, Kundu, Rahaman; opened): massive gravity alone grows like s³ unless c₃ = 1/4. We agree. It repeats 2311.00022's claim for the case with gravity.

**[1910.11799](https://arxiv.org/abs/1910.11799)**, [1912.10018](https://arxiv.org/abs/1912.10018), [2011.05190](https://arxiv.org/abs/2011.05190) (abstracts only) put forward-limit positivity on several interacting *massive* spin-2 fields. There's no massless pole.

**[1806.10607](https://arxiv.org/abs/1806.10607)** (abstract only): the strong-coupling scale of this system is at most (m²M_Pl)^⅓.

**[2612.38006](https://arxiv.org/abs/2612.38006)** and [2608.05273](https://arxiv.org/abs/2608.05273) (abstracts only) ask for growth like E² at fixed angle, as in extra dimensions, and find that scalars are needed. That's a stronger demand than ours and a different method.

## The clash with 2311.00022

The paper: "We prove that the scattering amplitude grows strictly faster than s² in any such theory." We opened it and its notebook, `all_computations.nb`.

**It isn't a difference of scope.** They work at tree level in four dimensions, with one massive spin-2 particle, a massless graviton, lower spins and any finite number of derivatives. They demand minimal coupling, 2g₁ = g₂ = 2g₃ ≠ 0. Bimetric theory with β₁ = β₃ is inside that.

**There's a counterexample in their own terms** (NUMERICAL, one agent). Minimal coupling, every other cubic coupling zero, plus contact terms with at most two derivatives and real coefficients. All 625 helicity amplitudes then have growth coefficients beyond s² of about 10⁻¹⁴, against 1.1 before the contact terms. Their "maximally natural scenario" says no such solution exists.

**Where it seems to go wrong.** The notebook symmetrises its contact terms with rules that hold when all four momenta are incoming. It then evaluates ε·p₄ with the outgoing momentum and no minus sign.

| Our port of the notebook's list | As coded | Sign corrected |
| --- | ---: | ---: |
| Independent structures (they say 97) | 197 | 97 |
| True structures with ≤ 2 derivatives it can't reproduce | 27 of 32 | 0 of 32 |
| Size of its failure under exchanging 1↔2 and 3↔4 | 2 | 10⁻¹⁵ |
| Minimal gravity coupling allowed with real couplings? | no | yes |

As coded, our port gives back exactly the solution they print and reject for having imaginary couplings.

**What we haven't done:** rerun their Mathematica, test their general case with more derivatives, or contact them. Their physics conclusion, that these theories can't stand alone, may well be right: our bounds point the same way by another route. Their proof needs redoing.

## What was searched

All on 30 December 2026.
- **INSPIRE**, every paper listed as citing 2304.02550 (78), 2311.00022 (6), 1708.05716 (71), 1706.02712 (211), 1712.10020 (63), 1806.10607 (37), 2311.17015 (7), 2607.15507 (2) and 2609.10760 (0). Read by title, then abstracts where the title or abstract mentions bimetric, bigravity, massless spin-2 or an isolated spin-2. The 2026 papers were all read by title.
- **arXiv**, 25 queries mixing bimetric, bigravity, Hassan–Rosen, multigravity, massive spin-2, massive graviton and spin-2 dark matter with positivity, dispersion relations, sum rules, graviton pole, time delay, causality, Regge, bootstrap, unitarity and swampland. Bigravity with "positivity bounds", bigravity with "time delay", Hassan–Rosen with unitarity, and massive spin-2 with "graviton pole" returned nothing.
- **Zenodo**, 11 queries, newest first. The nearest is [25733058](https://zenodo.org/records/25733058), 28 December 2026, on *scalar* scattering with gravity.
- **GitHub**, 6 repository searches. Nothing relevant.
- **The web**, two searches. Nothing closer.

## Gaps

Most citing papers were judged by title or abstract. Talks, theses and papers not in English weren't searched. The search was by one agent. We're not aware of any relevant paper that we tried and failed to open.
