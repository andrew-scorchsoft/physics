# Prior work: has anyone held the spacetime volume fixed?

**28 December 2026. Test V4, the full search. Written by an AI agent.** It covers only the version with V₄, the diamond's volume in space *and* time, held fixed. The [earlier search](PRIOR-WORK.md) covers the version with V₃, the volume of space. Quotes come from the versions we opened. Lines marked *our inference* aren't in any paper, and nobody has checked them. This search didn't check the maths of our result.

## Verdict

**The rule itself is already published, twice, this month. So is the correction to Wang's formula. The graviton result isn't, as far as we could find.**

| Question | Verdict | What is left |
| --- | --- | --- |
| **1. Holding V₄ fixed in entanglement equilibrium** | **KNOWN** for matter, to first order, in tiny diamonds | The exact version for any size and profile. The whole second-order part |
| **2. Area change at fixed V₄ equals the graviton modular Hamiltonian** (and Bel-Robinson for tiny diamonds) | **We found no earlier example** | All of it |
| **3. The wrong coefficient in Wang's V₄ formula** | **KNOWN** since 22 August 2026, both errors located | Nothing. Drop it as a finding of ours |
| **4. A reason to fix V₄** | **PARTLY.** Reasons and objections are both in print | A reason that explains the graviton cancellation. Nobody has one |

**The four finds that hurt most**

1. **A Zenodo note of 1 December 2026 holds V₄ fixed and gets Einstein's equation**, using the area alone. It says fixed V₃ gives the same coupling and a fixed tip-to-tip time doesn't work ([24712926](https://doi.org/10.5281/zenodo.24712926)).
2. **A second Zenodo preprint, 12 December 2026, does it independently** ([25110976](https://doi.org/10.5281/zenodo.25110976)).
3. **The slip in Wang's paper was found and located four months ago**, and Wang is reported to have confirmed it ([22051160](https://doi.org/10.5281/zenodo.22051160)).
4. **Jacobson and Visser argue in print against fixing a spacetime volume** ([2212.10607](https://arxiv.org/abs/2212.10607)).

**What helps us:** neither V₄ note goes to second order, mentions gravitons or claims a maximum. The first says so outright: "Only stationarity is used; no second variation is computed."

## 1. Holding V₄ fixed

### Who has done it

**Van den Berg, "Entanglement equilibrium with the mean causal-set action of an interval", version 2, 1 December 2026.** Four pages, labelled an internal working note. In a causal set, counting points measures V₄, so he fixes the expected count. His table in section 2 gives the area response with curvature R_uu and R:

| Held fixed | Area response |
| --- | --- |
| V₃ | R_uu + R/2 |
| V₄ | R_uu + 2R/3 |
| Tip-to-tip time | No R_uu term |

That's the same as the "tiny balls" argument in [gaps.md](checks/gaps.md). Other quotes:

- Abstract: "The test does not single out the BDG functional: the area alone at fixed V4 passes it too."
- Abstract: "We do not derive the matter entropy from a causal set, establish maximality, or treat conditioning on the exact cardinality".
- Remark 2: "The physical meaning of fixing spacetime volume needs discussion". He cites Jacobson and Visser for the case against.

His Proposition 1 gives Einstein's equation with a cosmological constant, "relative to an admissible local MSS reference" (maximally symmetric spacetime).

**Vi, "Sub-Matsubara Pole Freedom … and Fixed-Four-Volume Unimodular Equilibrium in Fermionic Spectral Entropy Gravity", 12 December 2026.** Section V.B is called "Fixed four-volume, rather than fixed waist volume". Eq. 36 is the area change at fixed V₄, −(4πℓ⁴/15)(G_uu + R/6), which equals van den Berg's. "The R/6 term is a real consequence of the four-volume constraint." Theorem 5 compares different directions, so the R/6 cancels, and gets the trace-free Einstein equations plus a constant. It uses the first law for conformal matter only.

Neither has a journal reference that we found. We didn't check their maths beyond seeing that the two agree with each other and with gaps.md.

### What is left for us

- The exact identity 8R δV₃ − 12 δV₄ = 8πG ∫ F T d⁴x, for any size of diamond and any profile. We found no earlier example.
- That for traceless matter the match with K is exact, for any profile. The tiny-diamond version follows from either note, and from [Gibbons and Solodukhin](https://arxiv.org/abs/hep-th/0703098).
- Everything at second order.

### Who comes close without doing it

| Work | What it has |
| --- | --- |
| Le, [2307.03301](https://arxiv.org/abs/2307.03301) (2023) | **A real theorem about this pair of quantities.** Among cuts of a light cone in flat spacetime with the same area, the flat round one has the largest V₄. So at fixed V₄, the round edge has the least area. It has no gravity or entropy in it. **Cite it** |
| Toupin, "The Volume Constraint in Entanglement Equilibrium", [24629198](https://doi.org/10.5281/zenodo.24629198) (dated 23 October 2026, posted 17 November) | Argues that V₃ is the only possible constraint at first order (Theorem 8), and that the unimodular constraint on V₄ is a different thing. See section 4 |
| Kirpitch, [24506777](https://doi.org/10.5281/zenodo.24506777) (24 November 2026) | Compares frames at fixed V₃. "No four-volume enters" |
| Alonso-Serrano and Liška, [2008.04805](https://arxiv.org/abs/2008.04805), [2009.03826](https://arxiv.org/abs/2009.03826), [2112.06301](https://arxiv.org/abs/2112.06301), with Garay in [2409.06645](https://arxiv.org/abs/2409.06645) | Entanglement equilibrium and unimodular gravity together, **but the diamond's V₃ is held fixed.** 2409.06645 has "the area perturbation at fixed volume" of the ball. 2411.07856 says its method "allows us to sidestep fixing the (generalised) volume" |
| Banihashemi, Jacobson, Svesko and Visser, [2208.11706](https://arxiv.org/abs/2208.11706), and Banihashemi and Jacobson, [2204.05324](https://arxiv.org/abs/2204.05324) | Nothing on fixed V₄ in a keyword search of the full text |
| Fiol and Garriga, [0809.1371](https://arxiv.org/abs/0809.1371) | Black hole and de Sitter path integrals "over histories with fixed 4-volume". No diamonds |

**Papers citing Jensen, Sorce and Speranza (2306.01837).** INSPIRE's full-text index finds none that uses "four-volume" or "4-volume", and only 2409.06645 uses both "spacetime volume" and "fixed volume". That paper fixes V₃. So we found nobody who has taken up the choice that their section 3.3 leaves open. Their own example there is "the functional A − kV, where V is the spatial volume".

## 2. The graviton statement

**We found no earlier example**, for tiny or finite diamonds, of any of these:

- the area change at fixed V₄ being proportional to the Bel-Robinson energy;
- the area change at fixed V₄ being equal to the vacuum's graviton modular Hamiltonian;
- V₄ and the Bel-Robinson energy combined in a small-sphere or quasi-local energy result.

**Closest published pieces**

- **Wang, [1904.01034](https://arxiv.org/abs/1904.01034), section VII**, invites it: "It is still possible that one can directly connect area deficit with T₀₀ or W, with the size ambiguity X_m determined by holding some quantities fixed". He gives the area and V₄ of a vacuum diamond and never combines them.
- **Pellegrin (22051160), section 2.1**, has the right V₄. He says Wang's conclusion still stands, that this volume "is not Bel-Robinson-clean". That's about V₄ alone, at a fixed tip-to-tip time. He doesn't discuss area at fixed V₄.
- **Z.-W. Wang and Braunstein, "Spacetime Atoms Count Gravitational Superenergy"** ([scripts, 24962477](https://doi.org/10.5281/zenodo.24962477), 8 December 2026). The record says that counts in a small vacuum diamond depend on the Weyl tensor "only through the Bel-Robinson superenergy along the interval axis and the Kretschmann scalar". V₄ is one such count. **This is the group nearest to our tiny-diamond result.** We couldn't find the paper, only its scripts.
- **Jacobson, Senovilla and Speranza, [1710.07379](https://arxiv.org/abs/1710.07379)**, do the same job at fixed V₃, where it fails.
- **Wang's quasi-local energy papers**, [1909.11973](https://arxiv.org/abs/1909.11973) and [2001.08485](https://arxiv.org/abs/2001.08485), use light-cone cuts. We found no V₄ condition in either.
- **Silva, [2611.36695](https://arxiv.org/abs/2611.36695)**, November 2026, works with graviton focusing and the corner area of a finite diamond at second order. No fixed volume, no modular Hamiltonian of the diamond.

**A trap** (*our inference*). Take Wang's area and Pellegrin's V₄ for a diamond set by its two tips. Fixing V₄ then gives

    δA = 4πR⁶ (E²/756 − B²/420),

not −(E² + B²)/420. So the magnetic half follows in one step from published formulas, and the electric half comes out with the wrong sign. The full match needs the *stationary* edge. Anyone who tries this quickly will decide V₄ doesn't work, so a write-up has to explain the edge at the start.

## 3. The coefficient in Wang's paper

**KNOWN. Three groups got there before us, with our numbers.**

- **arXiv:** there are two versions, v1 (1 April 2019) and v2 (22 August 2019, "published version"). Both print the same formula. The arXiv, INSPIRE and Crossref records show no erratum (28 December 2026). We couldn't open the journal page.
- **Pellegrin, 22 August 2026**, eq. 7, corrects it in every dimension. The 108 should be 116, and 6(d+2)(d+6) should be 3(d+2)(d+6). In four dimensions, δV/V = (17E² + 3B²)T⁴/10080, with T the tip-to-tip time. **That's exactly our 17E²/3780 + B²/1260.**
- He also finds where both slips are. One is a sign: Wang's eq. 77 has +2E_ik E^k_j and should have −2. The other is a factor of 2 in the last integration. Our "0.4% that I haven't traced" is the sign. We checked with a short script that changing it gives 17/3780.
- He writes that both were "confirmed by the author of [9] (J. Wang, private communication), who has indicated that the published versions will be updated accordingly". Nothing has been updated yet.
- **Abdel-Sattar, 24 December 2026** ([25609057](https://doi.org/10.5281/zenodo.25609057)), gets δV = πℓ⁸(255E² + 45B²)/14175, the same again. He tests it on an exact plane wave and on Schwarzschild. He says the source of Wang's error "is not located".
- **Z.-W. Wang and Braunstein's** scripts test the same (17E² + 3B²)/10080 on two exact spacetimes, and note that Wang's formula gives 127 where they get 127.5. We read their saved output and didn't run them.

**This helps test V2 a lot.** Four calculations agree with each other and not with the printed formula. Ours is the fourth, not the first.

**An older paper everyone misses:** Schimming, "Lorentzian geometry as determined by the volumes of small truncated light cones" ([Archivum Mathematicum 24, 1988](http://dml.cz/dmlcz/107304)), expands the volume of one flat-topped light cone to this order. It isn't the diamond.

**Watch out for** [19364212](https://doi.org/10.5281/zenodo.19364212), which cites Wang as showing that the diamond's *volume* change depends only on E² in four dimensions. That isn't what Wang's volume formula says.

## 4. Why V₄? Reasons and objections in print

### Reasons

| Reason | Where | Does it explain our result? |
| --- | --- | --- |
| In a causal set, V₄ is the number of points, so the entropy and the constraint both come from counting | Van den Berg, 24712926 | No |
| The amount of information a region can hold should be proportional to the V₄ of its domain of dependence: V(O) = v ln dim A(O) | Raasakka, [1705.06711](https://arxiv.org/abs/1705.06711), section on finite-dimensional local algebras | No, but it's the best physical reason we found. Fixing V₄ would mean fixing the size of the state space |
| Λ and V₄ are partners, as in unimodular gravity. Sorkin asks whether to fix the 4-volume in the sum over histories | Sorkin, [gr-qc/9706002](https://arxiv.org/abs/gr-qc/9706002), section VI. Etkin and Rassouli, [2601.07911](https://arxiv.org/abs/2601.07911), call Λ "conjugate to spacetime volume" | No |
| Area at fixed V₄ has a sharp isoperimetric theorem | Le, 2307.03301 | It makes the edge rule natural |
| Section 3.3 of 2306.01837 allows any functional with the right first-order change | [gaps.md](checks/gaps.md) | It permits V₄. It doesn't prefer it |

**V₃ isn't on firm ground either.** Visser's thesis ([1908.05469](https://arxiv.org/abs/1908.05469)) calls fixed volume "an input of the derivation of the Einstein equation without a clear physical motivation".

### Objections

1. **Jacobson and Visser, 2212.10607.** They consider fixing the *Euclidean* spacetime volume. It "admits a saddle; however, this is not a physically valid way to implement the constraint that the ball has a particular 'size'", because states "are enumerated *at one time*". They soften it: "the fixed spacetime volume partition function can perhaps be understood as a weighted sum dominated by spatial balls of a given size". Their companion paper, 2212.10608, doesn't return to it. *Our answer, untested:* ours is a Lorentzian region set by its edge, so its V₄ is fixed by data at one time.
2. **Toupin, Theorem 8.** Any smooth constraint that makes the entropy stationary must agree with fixed V₃ at first order. V₄ does agree when the matter is traceless (*our inference*), so this doesn't rule it out. His theorem assumes a first law like the one for conformal matter, so it doesn't settle matter with a trace. He says himself that this "is not a nonlinear classification".
3. **Matter with a trace.** Both V₄ notes find the extra scalar term. They remove it with a cosmological term or by comparing directions. A referee will say V₃ needs no such help.
4. **It could look picked to fit.** We found nobody who predicted that V₄ would fix the graviton mismatch. That's good for priority and bad for motivation.

## Who is closest to publishing the graviton part

1. **Van den Berg.** He has the rule, and had already worked with area, V₃ and exact plane waves in causal sets ([24408035](https://doi.org/10.5281/zenodo.24408035)). The missing step is the second order.
2. **Z.-W. Wang and Braunstein, and Pellegrin.** They have V₄ at second order. The missing step is the area.
3. **Jacobson, Speranza and Visser**, who have the fixed-V₃ calculation.
4. **Alonso-Serrano and Liška**, who have the Bel-Robinson term and the unimodular setting.

The first two arrived in the last four months, on Zenodo only. INSPIRE lists neither V₄ note nor Pellegrin's. **This could be overtaken quickly.**

## Would it matter, and to whom?

**If "hold V₄ fixed, not V₃" holds up at second order, a small field would use it.** It would be worth more than the fixed-V₃ mismatch on its own.

- **People who use entanglement equilibrium** (Jacobson, Visser, Speranza, Alonso-Serrano, Liška and others). They could keep the claim that empty space is the most entangled state, for gravitons and light. They'd have to change what is held fixed, or say why not. Jacobson and Visser's path integral is built on V₃, so it bears on their choice directly.
- **People building algebras for regions in gravity** (Jensen, Sorce, Speranza, Chandrasekaran, Flanagan, Satishchandran). Section 3.3 says the rule for the region doesn't seem to affect their entropy formula. Our result suggests it decides whether the state they need exists.
- **Causal-set theorists.** V₄ is the quantity they count, so it would link their setting to a graviton entropy result.
- **People working on quasi-local energy.** It would give an area rule that yields both the Bel-Robinson energy in vacuum and T₀₀ for traceless matter. The published rules manage one or the other.

**Most physicists wouldn't do anything differently.** Einstein's equations come out either way. The effect is tiny, nothing can be measured, and it fails for matter with a trace, which is most matter. It hasn't met this project's bar.

**The biggest gap is the reason.** Without one, a fair referee will call it a neat identity. With one, it says what a gravitational subsystem is.

## What we must not say

- That holding V₄ fixed is our idea, or that we showed Einstein's equation survives it. Credit van den Berg and Vi.
- That we found the error in Wang's formula. Credit Pellegrin, then Abdel-Sattar.
- That nobody has considered fixing a spacetime volume. Jacobson and Visser did, and turned it down.
- That it works for all matter.
- That we've looked everywhere. These Zenodo records don't show up on arXiv, and two searches on the web missed them.

**To change in our files:** "The clash" in gaps.md, and test V2 in the README, should credit Pellegrin. The paragraph in gaps.md on whether Jacobson's derivation survives should credit van den Berg and Vi.

## What we searched, 28 December 2026

- **INSPIRE.** Papers citing Wang 2019, Jacobson-Senovilla-Speranza, Gibbons-Solodukhin and Jacobson-Visser 2022, read by title. Papers citing Jacobson 2015, Jacobson-Visser 2018 and Jensen-Sorce-Speranza, by abstract keywords and by full-text search inside each list. About 65 queries, many of them full-text, on fixed four-volume, spacetime volume, causal diamonds, Bel-Robinson, small spheres, unimodular gravity and modular Hamiltonians. Recent papers by the main authors.
- **arXiv.** Abstract searches on the same words, up to 23 December 2026. Two final date-limited searches for September to December timed out.
- **Zenodo.** About 35 searches. This is where the closest work was. Some returned errors and were repeated. One batch was cut short, so "maximal entropy" and "modular Hamiltonian" with gravitons were searched only in part.
- **GitHub.** One repository search, with no hits. We couldn't search code. We cloned Abdel-Sattar's repository, first committed on 24 December 2026, and didn't run it.
- **Web.** A handful of searches. The two on fixed V₄ found none of the Zenodo notes.

**Opened and read in the parts quoted:** all the papers and records quoted above. We read van den Berg's note in full and the others in part.

**Only searched by keyword:** 2204.05324, 2208.11706, 2212.10608, 2411.00267, 2507.22977, 2606.06372, 2607.26672, 2610.22398, 2612.15375 and 2612.37643.

**Couldn't open or didn't:** Wang's supplement and journal page; the Wang and Braunstein paper itself; Henneaux and Teitelboim 1989; Myrheim 1978; Schimming and Matel-Kaminska 1990; the theses of Banihashemi, Liška, Ribisi and Andrade e Silva; 2612.29682 (the download failed).
