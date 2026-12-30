# Scout report: clashes

30 December 2026. I scanned extracts from several hundred abstracts of 2025 and 2026 with words like "contradicts" and "comment on". I opened both sides of two clashes and did a calculation on each. **Neither meets the bar in `CLAUDE.md`.** The first is a clear result that specialists would use.

## 1. String theory's S-duality survives a test it was said to fail

**Claim.** A February 2026 paper says multi-instanton effects on a D3-brane rule out Green and Gutperle's S-duality formula. I find two slips in the instanton counting. Fix both and the calculation gives their formula exactly, for every instanton number k I checked (up to 8).

**The two sides**
- [hep-th/0002011](https://arxiv.org/abs/hep-th/0002011), Green and Gutperle: the k-instanton part of the D⁴F⁴ coupling is Σ 1/d over divisors d of k. That comes from h(τ) = ln|τ₂η(τ)⁴|.
- [2602.21281](https://arxiv.org/abs/2602.21281), Scheinpflug, Wang and Yin: string field theory gives p(k)/k, where p(k) counts partitions. They agree at k = 1 only, and write "Our calculation has thus ruled out the conjecture". Only v1 exists.
- [2612.27028](https://arxiv.org/abs/2612.27028) (16 December 2026) already repeats the conclusion: "modular completion by itself is not sufficient for generic unprotected couplings".

**What I calculated** ([script](clashes/d3_multi_instanton.py))
- **Slip one: disconnected pieces.** They regulate the matrix integral and send the mass m to 0. At that point it is the full partition function, which includes separate groups of instantons. In exact arithmetic, ln Σ Z_k q^k = c Σ_k (Σ_{d|k} 1/d) q^k for k ≤ 8 at three random deformations. Here c is the centre-of-mass factor. So the connected part is Σ 1/d whatever the regulator. For k = 2, p(2) = 2 is 3/2 plus ½·1², and the ½ is two separate single instantons.
- Their claim that the answer doesn't depend on the regulator fails. For k = 2 it runs from 3/2 (c = 0) to 2 (c = 1), depending on how m goes to 0.
- **With no regulator at all**, the k = 2 integral is the Gauss–Bonnet integral on Eguchi–Hanson space. It is exactly 3/2, not 2. This is KNOWN: Dorey, Hollowood and Khoze ([hep-th/0105090](https://arxiv.org/abs/hep-th/0105090), section 4) say that p(k) is the full Euler number and Σ 1/d the bulk part that enters the amplitude.
- **Slip two: a power of k.** Equation (4.14) has k^(−7/2). That is right for 10 bosonic and 16 fermionic centre-of-mass modes, but the equation pulls out only 4 and 8. That gives k^(−5/2). Separate instantons also fail to factorise with −7/2.
- **Together:** −5/2 + 2 (photon insertions) + 1/2 (their 4.23) = 0, so the coefficient is Σ 1/d with nothing left over. Fixing only one slip doesn't match.

**Label:** the k = 2 value and the k-power are PROVED at the level of a short hand calculation, but unrefereed. The step from regulated to unregulated for k ≥ 3 is a standard cluster argument, not a written proof.

**Who would act differently?** People who use string field theory for D-instantons, and people who fix brane couplings by S-duality. They would stop quoting this as a counterexample. It would become a first-principles check of S-duality in a coupling that supersymmetry isn't known to protect. The paper blames possible cusp forms for the mismatch. A match for all k would leave no room for a finite sum of them.

**How it could still die**
- A hidden factor of k elsewhere in their measure. A referee should rebuild (4.4) to (4.24) from scratch.
- The authors may already be fixing it. I found no v2, comment or Zenodo record.
- Novelty is thin: Dorey, Hollowood and Khoze have the key fact, though for general k they inferred it from the Green–Gutperle formula.

**Fallback:** a short comment. **Odds:** 90% of a clear answer, 75% that it changes minds in a small field.

**First step:** one agent derives the k-dependence of (4.14) blind, from 2602.21281 sections 2 to 4 only. A second computes the unregulated k = 3 integral and checks it gives 4/3.

**The bigger follow-up.** If h(τ) is exact, each instanton sector has no string-coupling corrections at all. So the next-order correction around one D-instanton should vanish. If it does, something unknown protects this coupling. If not, S-duality needs a different function. Odds: perhaps 25%.

## 2. The hot early universe doesn't magnetise itself in equilibrium

**Claim.** A 2012 PRL says that ordinary matter with a lepton or baryon excess is unstable, and grows large-scale magnetic fields even in full equilibrium. The effect it relies on is exactly zero.

**The two sides**
- [1204.3604](https://arxiv.org/abs/1204.3604), Boyarsky, Ruchayskiy and Shaposhnikov (PRL 109, 111602; 81 citations): a nonzero Chern–Simons term, Π₂(0) ≠ 0, at order G_F below the electroweak scale.
- [2611.04304](https://arxiv.org/abs/2611.04304), a November 2026 comment: finds missing diagrams and gets different numbers, still not zero.
- [1612.00032](https://arxiv.org/abs/1612.00032), Kaplan, Reddy and Sen: energy arguments against the effect in stars. [1608.04940](https://arxiv.org/abs/1608.04940), Dvornikov: zero for massive electrons at one loop. [1502.01547](https://arxiv.org/abs/1502.01547), Yamamoto, and [1904.02700](https://arxiv.org/abs/1904.02700), Watanabe: Bloch's theorem forbids equilibrium currents. None of these states the full result for this plasma, as far as I read.

**The argument.** Put a uniform field B through a periodic box. Shifting A_z by 2π/(eL_z) is a gauge transformation, so the free energy can't change. A Chern–Simons term would change it by a fixed amount that doesn't shrink with the box. Electric charge, baryon number and lepton number survive, having no electromagnetic anomaly. So the coefficient is zero, to all orders in both couplings, at any temperature and density. The papers treat a weak-interaction energy shift as if it were a chemical potential.

**What I calculated** ([script](clashes/plasma_chern_simons.py)): lattice electrons with that energy shift, in a magnetic field. The current is 10⁻⁵ to 10⁻⁷ of the claimed one, with or without mass, and it falls as the box grows. NUMERICAL. This tests the energy-shift step, not the two-loop diagrams. The general argument is a sketch, not yet a written proof.

**Who would act differently?** People who cite the PRL as a source of primordial fields, and the comment's authors. The known instability from a temporary excess of right-handed electrons is untouched.

**How it could die:** a referee says it's obvious from Bloch's theorem. That is likely. **Fallback:** a two-page note with the exact rule: only charges with an electromagnetic anomaly can source the term.

**Odds:** 90% clear answer, 40% changes minds.

**First step:** write the lattice proof for photons plus Fermi interactions, then find which two-loop pieces cancel.

## Ideas I killed

- Third-order slow-roll inflation, large-scale white noise, pairwise kSZ against MOND, Hubble constant from lensed waves: the comment papers ([2603.06521](https://arxiv.org/abs/2603.06521), [2608.09897](https://arxiv.org/abs/2608.09897), [2610.34437](https://arxiv.org/abs/2610.34437), [2608.28765](https://arxiv.org/abs/2608.28765)) already give a decisive argument, judging by their abstracts.
- Hidden symmetry of null strings: [2609.07765](https://arxiv.org/abs/2609.07765) says it settles this.
- How many moving parts f(T) and f(Q) gravity have (Q0541): a random-point rank count would fit, but few physicists would change course.
- Do ripples spread in loop quantum gravity (Q0956)? The authors' volume-operator check is doable, but a nonzero number only supports a weak meaning of "spread".
- Strong CP, and loop corrections in ultra-slow-roll inflation: crowded.

I found no strong case of a method from another field that solves a listed problem at once. I filtered the 1,078 problems by score and didn't read them all.
