# G49 research map — start here

**Snapshot: 2 January 2027, merged PR #320 (`081e743274bd900a59d55191a6fdc3fc80535259`) plus D537–540 in this update.** This is the maintained, selective entry point for the D(-1)/D3 follow-up, not a new proof. All results are AI-derived/AI-checked; no specialist validation. See the linked manuscripts for exact assumptions, signs, formulas and executable tests. Do not read the entire exploration or the global generated registries.

**[Lessons worth keeping](LESSONS.md):** the 80/20 lessons, failed shortcuts and what to test first.

**[Cross-track bridges](BRIDGES.md):** shared divisor spectra and marked Gaussian responses, direct tree-to-annulus reuse, finite M5/IIB contact mechanisms, and geometric/measure matching.

## 1. What are we trying to decide?

In the normalization of [SWY, 2602.21281v1](https://arxiv.org/abs/2602.21281), §3 (3.16) and §5, strip the complete leading charge-one D-instanton prefactor from the analytic local eight-derivative four-photon (D⁴F⁴) D3 amplitude, separating physical massless poles/thresholds in a **single consistently matched prescription**. Determine the relative coefficient in

```
R(g_B) = 1 + c_(1/2) sqrt(g_B) + c_1 g_B + ...
```

The [Green–Gutperle conjecture](https://arxiv.org/abs/hep-th/0002011) predicts no relative algebraic fluctuation. **Best candidate: zero; actual full physical c_(1/2) remains unproved.** A genuine nonzero is equally valuable. Do not promote a conditional cancellation into a physical result.

[SWY §1](https://arxiv.org/html/2602.21281v1#S1) states that this coupling is unprotected by ordinary supersymmetry and “not subject to any known non-renormalization property”; that does not exclude additional microscopic protection. The merged [D502](d502/README.md)/[D520](d520/README.md) full-source complex has two unrestricted classes (four on the rank-one cone), so supersymmetry and the extended master equation alone are insufficient. The [D519](d519/README.md) one-boundary absolute topology filter removes them in that restricted model; physical gauge measure, source matching and uniformity remain unproved.

**Stretch goal (after the physical decision):** extract necessary and sufficient protection criteria combining topology, extended SUSY/BV, transported source/measure and uniform integration; check prior art and seek counterexamples on distinct observables, branes or higher orders. Consider a standalone methods paper only for genuinely novel, reusable results.

Separate targets: (i) charge-two leading ratio 3/2 rather than 1 in compatible stripped SWY conventions, and general divisor sum; (ii) ordinary g_B order, only after half-order; (iii) D⁶F⁴ and wrapped M5/other observables, which can test mechanisms but do not prove this coefficient; (iv) Agmon's separate bulk two-dilaton annulus coefficient a_1=1/8, *not* the D3 half-order. See [routes and evidence](ROUTES.md).

## 2. Fastest path through the evidence

Read in this order (one page per row, not every subfolder):

| Route | Key result | Do not confuse it with | Start here |
| --- | --- | --- | --- |
| Finite algebra (current strongest classification) | Exact characteristic-zero restricted weight-six BV inclusion; every allowed closed element is exact in the specified algebra | Actual physical extended QME, source chart, or integrated physical amplitude | [D520](d520/README.md), [D519](d519/README.md) |
| Physical source / Ward | Finite-momentum displacement/tilt comparison can replace problematic affine zero-momentum operation if the common Ward identity and continuous remainder hold | Hard-only subtraction or a frozen background identity | [D464](d464/README.md), [D521](d521/README.md), [D525](d525/README.md) |
| Graviton transfer | Under physical local matching, Ward and protected gravity input, photon and graviton nonzero Fourier modes share the predicted ratio; no fluctuations | Proof of those matching assumptions | [D425](d425/README.md) |
| Direct string computation | Actual individual CP-separated disks, annulus packets, gauges and contacts increasingly controlled; not all required sectors | Setting a selected diagram/ghost row to zero is not a sum over physical worldsheets | [D517](d517/README.md), [D510](d510/README.md) |
| Regulator / leading charge | Corrected action real-cycle fixed-rank comparison supports divisor-sum value with explicit convergence conditions | Physical marked OSFT contour and source transport | [D435](d435/README.md), [all-k note](../g49-all-k/README.md) |
| Integrated remainder | Conditional uniform sufficient bounds and explicit failure examples distinguish a finite formal jet from its integral | Uniformity for the actual global physical measure | [D514](d514/README.md), [D524](d524/README.md) |
| Independent dual probes | Wrapped M5 restricted seed cancellation and finite-volume localisation results | Full nonlinear M5 amplitude or flat D3 dynamics | [D518](d518/README.md), [D425](d425/README.md) |

The physical-premise checklist is [D502](d502/README.md), section 7, with the longer working note [PREMISE](d502/premise/PREMISE.md) and its dated corrections. The early inert-flux result is superseded by the full source multiplet. D520 audits the algebra, not the physical claims. [D503](d503/README.md) derives the massive Ramond source independently and shows that the row it feeds is not a physical correction on its own. Check current live claims and the latest merged result before using any of these.

## 3. The blocking proof obligations

Use the stable H-labels from that checklist, with the following distinctions:

- **H1/H5/H6:** actual open-closed SFT master equation, exact symmetries and leading normalization. Standard ingredients, not permission to assume a physical reduced action. [D539](d539/README.md) independently agrees with the surviving-face sign of [unmerged D535](https://github.com/andrew-scorchsoft/physics/blob/0deaaef8bc920c5eedfb2787f4ab00f73f2f5ed3/explorations/five-track-audit/g49-subleading/d535/README.md); [D540](d540/README.md) cancels the reflected compact limiting face in a constructed section, not all simultaneous corners or the physical master identity.
- **H2:** physical BV cycle, compact U(1) period and normalised Haar density, with the gauge-ghost normalization and collective-coordinate frame. An exact BV change can alter the body density; its compensation matters. [D502](d502/README.md) §5 leaves invariance under trivial symmetries open. [D528](d528/README.md) changes a raw ghost-frame coefficient with the true period unchanged; [D529](d529/README.md)/[D530](d530/README.md) match raw mass coefficients; [D532](d532/README.md)/[D533](d533/README.md) cover the five active omega directions in the co-transported leading quotient, not the physical SFT period or external spectator source. [D534](d534/README.md) corrects the neutral signs: the old D506 strict-map cancellation is withdrawn. [D536](d536/README.md) finds the full-field scalar fit c=h=0, while the sampled localized ghost anchor excludes both strict joint fits; physical H2 remains open.
- **H3:** genuine quantum BV integration over complement and frozen source/bulk modes. Include canonical and auxiliary sectors, closed exceptional Ramond modes, correct graded pairing and field-dependent source transport.
- **H4:** common massless-continuum subtraction, all exceptional delta-supported packets and sewn boundaries. Positive ordinary chain degrees do not dispose of distributions at zero momentum. [D531](d531/README.md) computes the attached mixed lower tree and a retained parent contact; the full vertical partner and signed master sum remain. [D537](d537/README.md) pairs the localized vector and auxiliary as one free QY packet, not an independent scalar response. [D538](d538/README.md) finds its cancelled inverse contact, not a repair of the co-transported strict-map defect.
- **H7:** physically calibrated, finite-momentum on-shell photon source equals the reduced constant-flux source for this local coefficient, with endpoint/contact terms, closed compensator and normalised collective-coordinate frame. A coordinate or soft Ward identity in a model is not the microscopic match.
- **H8:** uniform integration of the retained-field expansion through the desired order, including mixed fields, large separation and all source derivatives. A formal finite polynomial or local Gaussian bound alone cannot exclude a nonuniform contribution. D524 controls one actual exterior massless residue, not the full measure.

D519 additionally proves the ordinary disk topology filter in an **absolute** CP-labelled chart with independent closed sources. It does not automatically apply after substituting a flux-dependent closed compensator or changing quantum canonical charts. The D520 classification depends on this distinction. H2–4, H7–8 remain the central physical issues; no percentage-complete estimate is implied.

## 4. Fresh-agent workflow

1. Read the repository rules in [CLAUDE.md](../../../CLAUDE.md), this page, and only the one applicable row in [ROUTES.md](ROUTES.md). Run `python tools/active.py`; check branch/claim timestamps and unmerged dependencies before choosing a task. If this snapshot is stale, use the latest merged source and identify the exact changed blocker.
2. Run `python tools/related.py` with the observable and again with a different method/name. Open only the closest two or three source reports (and relevant dead ends). Prefer a result's exact primary references and reproduction script, not a copy of a prior agent's prose.
3. State which H-obligation (or distinct secondary target) the proposed calculation would actually discharge, what counterexample would falsify it, the physical section/contour/source normalization, and what is still assumed. If the target is already covered, use the existing result or park the route.
4. Keep independent reviews actually independent: give blind agents the question and primary sources, not the desired answer or the sections that contain it. Verify final revised text and code. Preserve failed models, signs, caveats, and exact provenance.
5. Claim one non-overlapping direction as specified in CLAUDE.md. Finish with the smallest surviving *physical* gap or a concrete obstruction, not another unspecific sufficient theorem. Publish a research branch and unmerged PR; no researcher contact or release.
6. **Maintenance:** if a result changes the decision, removes/creates a blocker, invalidates an earlier shortcut or establishes a genuinely better route, update this file, the relevant route row, or a meaningful [bridge](BRIDGES.md) in the same PR. Replace superseded text rather than appending a running diary. Date the snapshot and preserve links to the underlying proofs. Do not add routine checks or each new script. Target at most ~1,200 words here; route detail belongs in ROUTES, full calculations in the original directions.

For expert readers, the original [D295 exploration](README.md) preserves the early normalization and counterexamples. It is an archive, not the current status.
