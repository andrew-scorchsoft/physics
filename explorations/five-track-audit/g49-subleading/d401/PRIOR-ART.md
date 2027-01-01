# D401 — Independent prior-art and physical-soft identity screen

1 January 2027. Independent Dot literature pass. This is a literature/logic check, not a new microscopic computation, specialist review, or exhaustive novelty certification. It complements D391/D392 rather than independently reproducing their numerical results.

## Decision

No located source resolves the critical-IIB pure D(-1) thesis discrepancy, the particular Ramond seam constant, or the allocation of the finite closed-dilatino pole between the external-state map and the open collective-coordinate Berezinian. The closest recent primary paper is a genuine successful gauge/PCO consistency check in a **different** model. A useful independent physical control is the geometric soft theorem including **fermion** states, read alongside the explicit IIB composite connection: it requires external-state transport and cannot be applied to the collective-coordinate map alone. None of this picks 12π over 16π without the actual common-chart microscopic map. Do not describe the masked numerical agreement as an unconditional repair. No source controls the mixed-boundary D3 half-order either.

## A. The original discrepancy and its scope

- [Agmon, 2023 Harvard dissertation](https://nrs.harvard.edu/URN-3:HUL.INSTREPOS:37375763), Chapter 2, actual full thesis, distinction from 2022 coauthored paper. Eqs. (2.66)-(2.68), pp. 100–101: bracket 16π−6λ̃ and a₁=17/128−3λ̃/(64π), rather than 1/8 (the PDF's fraction 1/8 is split across lines). §2.2.3 explicitly acknowledges a remaining issue with the SFT parameters. §2.7 uses the Ramond propagator's X₀ at (2.173) and a disk PCO-raised dilatino at (2.183); Eqs. (2.184)–(2.186) combine the massless channel and remaining Feynman-diagram contribution. These are precisely in the neighbourhood of the disputed finite map. D392's BLIND-RWALL finds a term proportional to s/(1−y²) R^s whose integrated trace is finite: assigning it to θ versus the closed dilatino changes an individual row by 4π. This is not the same as missing the annulus wall.
- [Agmon–Balthazar–Cho–Rodriguez–Yin, 2205.00609v1](https://arxiv.org/abs/2205.00609), §2.5 and §3.1. Their C₁ ambiguity is fixed from supersymmetry (rather than the direct 2023 SFT calculation); (3.9)–(3.10) relate consecutive MRV amplitudes by the covariant derivative and give the recurrence. Thus the predicted value was already publicly constrained, but the outstanding achievement would be the independently computed, picture- and regulator-consistent SFT repair explaining the discrepancy. The 2022 paper is NOT the thesis and has different equation numbering.
- [Sen, 2104.11109v3](https://arxiv.org/abs/2104.11109), (4.50), fixes the leading instanton measure including g_s^{7/2} in canonical normalization and the rigid gauge group volume. It does not compute the one-scalar θ-map. In particular leading normalization by itself cannot distinguish two finite linear maps with equal zero-background normalization.

## B. W08: complete primary-paper check, not just an abstract

[Barman–Kaushik–Mahajan–Murdia–Sen, 2606.06596v1](https://arxiv.org/abs/2606.06596), 4 June 2026, entire primary arXiv PDF (including Appendix B). Relevant checks:

1. Introduction p. 5 references the coauthored 2022 calculation as [20] and Agmon's thesis as [31]; it states critical-string attempts encountered unresolved difficulties. The authors explain that the ZZ instanton considered here has neither bosonic nor fermionic collective coordinates. Their stated future step is to study such modes, not a claim to have finished the 10D computation.
2. §2.5 (2.43) chooses the type-0A ZZ boundary state in the NS sector. §7 obtains the type-0B annulus by doubling the 0A result, so it confers no extra 10D Ramond/open Goldstino check. The benchmark is the minimal-superstring cosmological constant insertion, not the physical IIB dilaton plus open Goldstino plus closed dilatino.
3. §§6.8.8–6.9: the net mixed closed/open amplitude follows from actual vertical boundaries (6.83),(6.86),(6.87). The result is g_gauge=λ̃/(π K₀) (6.88), and the complete annulus g=1/(2K₀) (6.89), matching the DDK-KPZ result (3.12). This directly checks the Sen-style rigid gauge parameter/ghost-volume contribution and its partner pieces *in the ZZ model*. It does not determine the IIB matter normalization, 10D field/collective-coordinate mapping, or D392 finite closed-channel pole.
4. Appendix B deliberately changes the closed puncture from symmetric holomorphic/antiholomorphic PCO to holomorphic-only. B.56's sum is proportional to ∫_ε^(1−ε)[1/x−1/(1−x)]dx=0, by endpoint-exchange symmetry, leaving the same B.57 amplitude. Combining B.24, B.29, B.31, B.33 and B.57 reproduces the full annulus. This is a powerful *whole-ledger* consistency protocol, not proof that arbitrary separated pieces are equal individually. Its footnote 29 explicitly credits similar annulus calculations in the 10D thesis. Even this closest precedent does not give the numerical Ramond seam or the θ-map.
5. Consequently, importing only the ghost piece or the PCO-independent total is insufficient. D391's tentative Y=2L comparison needs its own map of matter spectator, vertex normalization, pictures and physical cutoff. The 0A computation establishes a benchmark against which a proposed 10D chain should be tested, not the disputed 12π/16π.

## C. Primary soft/Ward controls and a precise non-implication

[Derda–Helset–Parra-Martinez, *Soft Scalars in Effective Field Theory*, 2403.12142v1](https://arxiv.org/abs/2403.12142), extends the geometric scalar soft relation to spin-1/2 fields and vector fields rather than dealing only with scalar amplitudes. For a kinetic metric k and derivative current ω, their (8)–(11) give the fermion connections Γ^p_Ir=k^{p s̄}(ω_{s̄rI}+k_{s̄r,I}/2) and the conjugate connection. The massless soft theorem (26) includes the connection covariant derivative of the amplitude and further propagator terms proportional to covariant derivatives of the mass matrix. In the identically massless case those latter terms vanish; the first term still acts on **all** external fermion indices, as well as coupling/background dependence. They establish (26) at tree level and explicitly describe extension to nonperturbative orders as an expectation, not a proof (conclusion). Spin-3/2 and open-string collective-coordinate maps are outside this derivation.

In the actual Type IIB theory, [Gaberdiel–Green, hep-th/9810153v3](https://arxiv.org/abs/hep-th/9810153), (2.8)–(2.11) explicitly give Q=dφ−dτ₁/(2τ₂) and P=i e^{2iφ}dτ/(2τ₂), charges ±1/2 gravitini and ±3/2 dilatini. The angle φ is the local U(1) gauge coordinate, *not* the physical dilaton. Fix φ=0 and vary τ₂ (the physical dilaton direction) at τ₁ fixed. Then Q=0 along this curve, whereas P=−dτ₂/(2τ₂) is nonzero. Thus a diagonal connection in a canonically normalized local U(1) frame is not automatically the disputed finite scalar trace; an off-diagonal spin-state map and change from SFT to canonical frame must be tested separately. The explicit string-frame transformations in [hep-th/0306095v1](https://arxiv.org/abs/hep-th/0306095), (1),(2), also exhibit a dilaton-gradient term in the gravitino transformation beyond Q. Do not assume that the scalar is simply a U(1) rotation of the dilatino or that an arbitrary proper picture carries the same external transport.

[Green–Wen, 1904.13394v2](https://arxiv.org/abs/1904.13394) §5, (5.2)–(5.4), maps a soft axiodilaton to the covariant derivative of the lower-point physical amplitude, and explicitly distinguishes the real dilaton soft limit from the modular complex one, with an Einstein/string-frame conversion. [2205.00609](https://arxiv.org/abs/2205.00609) (3.9) uses that identity. Both are constraints on **full physical on-shell amplitudes**. They do not identify a single off-shell finite SFT pole diagram's local map. In notation independent of the disputed values, a finite field-basis change λ'=(1+εM)λ shifts an external-state leg by M and the compensating amputated kernel by −M at first order. Therefore an identity for their fully contracted amplitude cannot determine either finite part separately without an external-state chart. This is an elementary reparameterization obstruction, not a statement that the physical amplitude is unconstrained.

[Sen–Zwiebach, 2405.19421v2](https://arxiv.org/abs/2405.19421) §4.2 (4.29),(4.38) and §5 propagator prescription, combined with [Moosavian–Sen–Verma, 1907.10632v2](https://arxiv.org/abs/1907.10632), provides the correct BRST/PCO sewing with X₀ for Ramond propagators. [Sen 2407.06278v2](https://arxiv.org/abs/2407.06278) formulates gauge invariance after integrating out D-instanton/open modes, but does not calculate the specific scalar insertion into the closed two-point map. The genuinely discriminating next primary test is the normalization/field chart of that **same physical external fermion amplitude**, including its mixing and the residue of the closed-channel propagator, with the θ-map defined in that chart. It is not another application of the full MRV soft recurrence.

## D. Bounded independent candidate screen

Downloaded and opened full primary PDFs/text; checked their scope, relevant equations and search hits. This is not a proof that no paper contains an unnoticed relevant remark. Combined with D391/D392, it strengthens the absence-of-known-direct-fix finding.

| Source | Screen conclusion |
|---|---|
| Agmon 2023 thesis | Discrepancy explicit; not a later repair |
| 2205.00609v1 | Exact MRV constant inferred by symmetry; no direct correction of thesis |
| 2606.06596v1 | NS ZZ minimal SFT PCO/gauge benchmark; no 10D Ramond θ-map |
| 2104.11109v3 | Leading IIB normalization, no linear dilatino/θ source |
| 2101.08566v2 | Leading D-instanton amplitude normalization; not the finite 10D map |
| 2210.11473v1 | Noncritical bosonic ZZ annulus/gauge moduli; no R-sector spin fields |
| 2405.19421v2 | R propagator X₀/BRST machinery; no specific thesis correction |
| 1907.10632v2 | Open/closed SFT construction, sewing and BV; not the finite amplitude |
| 2601.08973v1 | Critical mixed D1/D9 annulus, explicit PCO vertical cancellation; not D(-1) collective coordinates |
| 2608.20459v2 | Heterotic thresholds and vertical divergences, not a D-instanton boundary |
| 2407.06278v2 | D-instanton induced closed action gauge invariance, no evaluation of the pole |
| 2506.00120v2 | Type-II RR SFT field and diffeomorphism maps, no such instanton amplitude |
| 2612.39791v1 | Dilaton theorem / Poincaré–Hopf; no actual Ramond disk/annulus map |
| 2612.39804v1 | Arbitrary local-coordinate dilaton theorem, no critical-IIB instanton calculation |
| 2607.12031v2 | Type-II effective-action term, not finite pure instanton θ-map |
| 2611.13086v1 | Bulk IIB modular unfolding; no microscopic pole allocation |
| 1610.03481v1 | Soft closed massless superstrings, not boundaries or D-instanton collective maps |
| 1904.13394v2 | Physical bulk soft axiodilaton derivative, not local SFT partition |
| 2203.13021v3 | Modular covariance review; physical MRV effective interaction controls |
| 2403.12142v1 | Fermion geometric soft relation, at tree level; independent control, not microscopic closure |
| hep-th/9810153v3 | Explicit IIB coset connection and dilatino charge; chart control |
| hep-th/0306095v1 | Explicit IIB string-frame SUSY transformations; frame warning, no pure-instanton map |

Web searches: exact thesis title, Agmon + 17/128, Ramond + vertical integration, 0A/0B subleading instanton, and IIB dilatino soft geometry; no located result resolving the specific discrepancy. Public Zenodo exact-title, D-instanton/annulus, Agmon/Ramond API queries returned HTTP 403; web-indexed Zenodo queries found no pertinent exact-title or annulus/Ramond result. Zenodo search therefore incomplete. Do not upgrade the result or its novelty from this negative screen.

Independent INSPIRE citation-index check: record 3165856 for W08 returned two indexed citers, *The Odd-Intrinsic-Parity Sector of High-Energy Meson Scattering in Holographic QCD* and *Super Liouville theory on the torus: bootstrap and the super Virasoro minimal string* (titles screened only; neither identifies the critical-IIB repair). The 2205.00609 and exact thesis INSPIRE queries timed out on this pass; D391/D392 previously screened their wider citation lists. This is not an independent verification of those counts.
