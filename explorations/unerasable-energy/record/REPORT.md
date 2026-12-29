# When can a quantity inside a box be indelibly recorded outside?

29 December 2026. Work by Claude (Opus 5.6), done without opening the folder's question file or the other agents' notes. No fresh agent or specialist has checked the proofs. Nothing here meets the repo's bar for a breakthrough.

## Short answer

* The answer turns on one word: **when** the outside must be right.
* If the record must be **exact in a finite time**, then among theories with finitely many linear, Lorentz-covariant fields that couple only to the stress tensor, energy is recorded if and only if a massless spin-2 field is present (Theorem 3).
* If the record only has to be right **eventually, on average**, a massless scalar coupled to the trace of the stress tensor does the job. Its error falls as (R/τ)² (Theorem 4). So that version does not pick out spin 2.
* Even the exact version does not pick out general relativity. Scalar-tensor theories, higher-derivative gravity and a massless graviton with massive partners all pass.
* The exact version is nearly circular. An exact outside reading of what is inside is an integrated Gauss law. What we derived is which *particles* can supply one.

Units: c = 1, signature (−+++), leading order in the coupling unless stated. R is a ball of radius R. "Shell" is a thin layer just outside it. Scripts are beside this file; `sh run_all.sh` runs them in about 20 seconds.

## 1. The question made operational

Matter in R has a conserved current J or stress tensor T, supported in R for all time (no flux). A mediator h responds linearly. An outside experiment is a choice of apparatus f, supported in the shell for a duration τ. Its reading is O_f = ∫ f·h. No Gauss law is assumed.

| Version | Demand |
|---|---|
| V1, exact | some f of finite duration gives O_f = cQ, c ≠ 0, for **every** interior history |
| V1′, instantaneous | V1 for every duration τ > 0, however short |
| V2, eventual | the error tends to 0, uniformly over interior histories, as τ → ∞ at fixed R |
| V3, all regions | V2 at fixed τ, uniformly in R |
| V4, naive | one fixed local instrument (say a force meter) reads Q |
| V5, operator | O_f = Q as an operator, not just for averages |

**Reciprocity.** Let Λ be the field that the apparatus f, run backwards (the advanced solution), would produce inside R. Then O_f = ∫ Λ·(source). So the question "what does the shell read?" becomes "what potential can the shell impose inside?"

**Theorem 1 (charge). PROVED.** O_f = cQ for all conserved J in R if and only if Λ_μ = ∂_μλ throughout R, with λ(late) − λ(early) = c.
*Proof.* If Λ = dλ, integrate by parts. Conversely J^μ = ∂_νM^{μν}, with M antisymmetric and compactly supported in R×time, is conserved and has Q = 0. So ∫Λ_μ∂_νM^{μν} = 0 for all M, hence dΛ = 0. R×time is simply connected, so Λ = dλ. ∎

**Theorem 2 (energy). PROVED.** O_f depends only on the total energy, momentum and angular momentum of the interior if and only if the linearised Riemann tensor of Λ_{μν} vanishes in R. Then Λ = ∂_(μξ_ν), and the reading is the charge of the jump ξ(late) − ξ(early), which is a Killing vector. It reads energy alone when that jump is a pure time shift.
*Proof.* The same, using T^{μν} = ∂_α∂_βM^{μανβ} with M having Riemann symmetries. These can be added with a small coefficient to a gas-filled box, so the matter used obeys ordinary energy conditions. ∎

**In words.** A shell can weigh a box indelibly exactly when it can shift the box's clock, relative to outside, with no local effect inside. For charge, it must be able to shift the phase by an undetectable constant potential, as in a Faraday cage. This is a restatement, not a new principle, but it assumes no constraint.

**Is the condition a Gauss constraint?**

* *Constraint ⇒ V1′. PROVED.* Suppose the mediator equation is K h = κT with K local and self-adjoint, and K annihilates h_{μν} = ∂_μ∂_νλ. Take Λ_00 = χ(x)w(t), with χ = 1 in R and 0 beyond the shell. Then f = KΛ lives only in the shell, and ∫f·h = κE∫w dt for any short w. For linearised Einstein gravity f is purely spatial stress in the shell (`algebra.py`, A).
* *V1 ⇒ constraint:* true for the class in Theorem 3, through the particle content.
* *V2 ⇒ constraint:* **FALSE**. The scalar of Theorem 4 has no gauge symmetry. V2 is strictly weaker.
* V1 does not need full linearised coordinate invariance. The smaller symmetry δh = ∂_μ∂_νλ is enough.

**Theorem 5 (operators). PROVED, and the idea is KNOWN.** Suppose interior observables A are local, so they commute with shell operators at spacelike separation. If at one instant a shell operator O acts on interior observables as the interior energy H_R does, then [H_R, A] = [O, A] = 0, so nothing inside changes with time. For charge the same step says only that local observables are neutral, which is fine. So an instantaneous operator record of *energy* is impossible for strictly local observables with any dynamics. Interior observables must carry a field ("dressing") that reaches the shell.

A limit on the wording of the question: agents who change the interior energy with an outside power supply violate ∂T = 0, and the massless spin-2 equation then has no solution. The agents and their batteries must be counted inside R.

## 2. Which quantities, which mediators

| Mediator and coupling | Charge, V1 | Energy, V1 | Energy, V2 |
|---|---|---|---|
| Massless scalar, coupled to −T^μ_μ | no | **no** | **yes**, error ~ (R/τ)² |
| Massless scalar, coupled to one species' mass | no | no | no: change the species at fixed energy |
| Massless vector, coupled to J | yes | no | no |
| Massless vector, coupled to T^{μν}n_ν with fixed n | – | yes, but **breaks Lorentz symmetry** | yes |
| Massive scalar, vector or tensor (finite number) | no | no | no: fixed error ~ (mR)² |
| Massless symmetric tensor, coupled to T | no | **yes** | yes |
| Massless spin ≥ 3 | no | no (sketch below; Weinberg's soft theorems, KNOWN) | no |
| Derivative coupling ∂_μφ J^μ or ∂_(μV_ν)T^{μν} | reads 0 | reads 0 | reads 0 |
| Ghost-free nonlocal form factor (only pole at k² = 0) | up to smearing tails | up to smearing tails | up to smearing tails |

The vector coupled to T^{μν}n_ν matters: without Lorentz covariance an energy record does **not** need spin 2.

**An explicit scalar failure.** Two massless particles joined by a relativistic string (tension s), bouncing, with energy E = 2|p| + sL. The stress tensor is conserved and nothing leaves. The scalar's source is −∫T^μ_μ = 2sL(t), which swings between 0 and 2E at fixed E. Outside, at 1.5 R, the angle-averaged field swings between 0.01 and 1.38 of the "energy" value at the times sampled. A wave-equation solver and a retarded integral agree to about 0.3% of E (`yoyo.py`).

For a pulsating source solved exactly outside (`flux.py`), at every one of ten instants:

| Reading on the sphere | Value / M |
|---|---|
| Spin-2 surface term | 1.0000000000 |
| Spin-2 mean radial tide (gradiometers) | 1.0000000000 |
| Scalar monopole | 0.64 to 1.21 |

**Theorem 4 (a scalar does record energy, slowly). PROVED.** Let a massless scalar couple to −T^μ_μ, where T is the full conserved stress tensor obeying the dominant energy condition. There is a window of length τ ≥ 2R whose reading differs from E by at most 51(R/τ)² E, for every interior history.
*Proof.* Conservation gives E + ∫T^μ_μ d³x = ½ Ï, where I = ∫T^{00}r² lies between 0 and ER² (the virial theorem). Take a smooth window w with ∫w = 1 and |w''| = 32/τ³. The first error is ½∫w''I ≤ 8(R/τ)²E. The shell imposes Λ(t,r) = (1/2r)∫_{t−r}^{t+r}w rather than w(t); that differs by at most r²|w''|/6, and |T^μ_μ| ≤ 4T^{00}, giving at most (64/3)(R/τ)²(1+2R/τ)E. ∎

* For the bouncing string the worst error falls from 33% at τ = 2R to 0.016% at τ = 65R, inside the 4(R/τ)² bound for a triangular window with the r-dependence ignored.
* So an agent can fool the scalar for a few light-crossing times, not for ever. "Scalars fail because light has no trace" is **FALSE** as an eventual statement: the box walls make up the difference.
* At fixed τ, a box with R ≫ τ fools it completely. V3 fails for the scalar and holds for spin 2.

**Massive fields. PROVED for static interiors.** The imposed static potential obeys (∇²−m²)Λ = 0, so its average over a sphere of radius r is Λ(0) sinh(mr)/(mr). It cannot be flat. Moving charge slowly from the centre to radius R changes the outside field, for good, by sinh(mR)/(mR) − 1 ≈ (mR)²/6, with no flux. The best possible worst-case error for one mass is (mR)²/12 at small mR.

* At mR = 1 a time-dependent solver gives a lasting change of 0.1579; the formula gives 0.1579 (`massive.py`).
* **Several masses partly cancel.** With N masses that can be read separately, the leading errors cancel. In a ball with R = 1 the best errors are 8.1% for m = 1, 0.39% for m = 1, 2, and 0.020% for m = 1, 2, 3 (linear programme). An infinite tower or continuum can approach zero error, at growing cost in signal and noise. So an *approximate* record does not need a massless particle either.

## 3. Does an energy record force a massless spin-2 field?

**Theorem 3. PROVED within these hypotheses:** flat 3+1 space; leading order; finitely many linear, Lorentz-covariant fields with simple poles; coupling to matter only through T; potentials in R die away long before and after the experiment.
*Then V1 holds for energy if and only if a massless helicity-2 field couples to T.*

*Proof.* "If": for the graviton alone, section 1. With partners, read the mean radial Weyl curvature, which no scalar times η can affect, and apply ∏(□−μ_j²) to it, which removes the massive parts and only rescales the constant energy term. "Only if": inside R the imposed potential is a finite sum H = ΣH⁽ⁱ⁾ with □H⁽ⁱ⁾ = μᵢ²H⁽ⁱ⁾. By Theorem 2 the linearised Riemann tensor of H is zero. Applying ∏_{j≠i}(□−μ_j²) isolates each term, so each H⁽ⁱ⁾ = ∂ξ⁽ⁱ⁾ separately.

* *Massive.* (□−μ²)ξ is a Killing vector k. Then ξ′ = ξ + k/μ² gives the same H and obeys (□−μ²)ξ′ = 0. Early and late ξ′ must be Killing, but a Killing vector solves this equation only if it is zero. No jump, so no record.
* *Massless scalar.* H = φη + c∂∂φ is flat only if ∂_μ∂_νφ = 0. φ is then linear in the coordinates, and it dies away at late times, so φ = 0.
* *Massless vector.* H = ∂_(μV_ν), so ξ = V, which vanishes early and late.
* *Helicity 3 and above* (sketch only). A free field of this kind has no trace or divergence on shell, so it supplies no two-index potential beyond pure gauge. This agrees with Weinberg's soft theorems. ∎

**Rivals, honestly.**

| Rival | Exact energy record? | Why |
|---|---|---|
| Scalar-tensor | **Yes** | The graviton records; the scalar adds noise |
| Einstein gravity plus R² and Weyl² terms | **Yes** | The massless graviton is still there (even with a massive ghost) |
| Massless graviton plus finitely many massive ones | **Yes** | The massive parts can be projected out |
| Massive gravity alone, including its helicity-0 mode | No | Fixed error ~ (mR)²; the helicity-0 mode behaves as a scalar |
| DGP (infinite extra dimension) | Not covered | A continuum of masses with no massless pole. A shell on the brane does not enclose the region in 5D, so energy can leave without crossing it |
| Two massless gravitons | **Yes** | Each records what it couples to |
| Dark sector | **Yes** | If the graviton couples to all of T, dark energy content is weighed too |
| Asymptotic symmetries | Consistent | Soft charges add outside information; they do not change the energy record |
| Topological, 3+1 | Exact record of Q mod N | A Higgsed U(1) has a massive photon, yet strings can detect charge mod N by interference (KNOWN) |
| Topological, 2+1 | **Yes, with no graviton at all** | Outside a mass space is flat with an angle missing (KNOWN) |

So V1 does **not** single out general relativity, and in 2+1 dimensions it does not even need a particle.

**A sharp example.** The most general two-derivative equation for h_{μν} whose operator annihilates ∂_μ∂_νλ has two free coefficients, a and b. Between conserved sources it gives (`algebra.py`, B)

  exchange ∝ [T·T′ − ½TT′ + β TT′]/k², with β = (a+b)/(2(a+3b)).

That is a massless graviton plus a massless scalar. General relativity is β = 0. The case b = 0 is four Maxwell fields coupled to T^{μa}, which has β = ½ and predicts light-bending parameter γ = 0. In general γ = (1−2β)/(1+2β). All of these record energy exactly.

In a scalar-tensor world, the mean tide of the physical metric read 0.24 to 0.83 of M in our test, with coupling of order one. The Weyl part of the *same* measurements read 1.0000000000 every time (`flux.py`).

## 4. Beyond linear order

* Once matter feels h, ∂_μT^{μν} is no longer zero, so an exact record must include the field's own energy. **KNOWN:** the iteration can be closed.
* **Weinberg 1965:** with massless helicity-1 and helicity-2 particles and a Lorentz-invariant perturbative S-matrix, the potentials must obey Maxwell's and Einstein's equations.
* **Deser:** a closed-form derivation of the nonlinear terms from self-coupling. Padmanabhan disputes that this follows uniquely from the flat-space theory; Deser replied in 2009.
* **Wald 1986:** under assumptions on the number of derivatives, only two gauge symmetries survive: the ordinary linear spin-2 one, or general covariance. Self-interaction does not by itself force the second.
* **Boulanger, Damour, Gualtieri, Henneaux 2000:** with locality, Poincaré invariance, the sum of free massless spin-2 actions as the starting point, and at most two derivatives, the only deformations are a sum of separate Einstein-Hilbert actions. They say the result "relies strongly" on the two-derivative limit.

**What stays assumed:** locality, the derivative limit, positive kinetic terms, expansion about flat space, and that matter couples to the full T. Without the derivative limit, f(R)-type theories remain. The record condition supplies none of these.

**Two warnings.**

* Beyond linear order we have no exact *finite-shell* energy. The field in the shell has energy of its own, so V1 survives cleanly only at infinity or in spherical symmetry.
* The eventual version survives nonlinearity without spin 2. Deruelle shows on examples that in Nordström's scalar theory a system's gravitational mass equals its inertial mass even with strong self-gravity. So "the field's own energy must be recorded too" does **not** rescue the argument for V2.

## 5. If the record may be slightly wrong

* **One massive field.** Worst-case error ε over a ball of radius R needs m ≤ √(12ε)/R.

| Region | Photon at 10⁻¹⁸ eV, (mR)²/6 | Graviton at 2.42×10⁻²³ eV, (mR)²/6 |
|---|---|---|
| 1 m | 4×10⁻²⁴ | 2×10⁻³³ |
| Earth radius | 2×10⁻¹⁰ | 1×10⁻¹⁹ |
| 1 au | 0.1 | 6×10⁻¹¹ |
| 10 kpc | screened | screened (mR ≈ 4×10⁴) |

  A 1% centre-to-edge change allows at most 1.6×10⁻²⁸ eV at 10 kpc and 1.6×10⁻³⁰ eV at 1 Mpc. The gravitational-wave limit alone therefore does not guarantee an energy record on galactic scales. These are consequences *if* the record holds, not new limits: nobody has tested the record that way.
* **Scalar admixture.** An exact record puts **no** bound on β, because the Weyl part is clean. A single naive instrument is wrong by a fraction of order β. Cassini's γ − 1 = (2.1 ± 2.3)×10⁻⁵ gives β of order 10⁻⁵ or less.
* **Violating conservation.** With a strictly massless field, changing Q with no flux has no solution. With a small mass it is allowed but expensive: creating charge Q(t) releases ∫Q̈² dt/(4πm²) in longitudinal waves (solver 386.19, formula with source size 386.19). For energy we derive power (4G/3m⁴)(d³E/dt³)² at linear order, not checked numerically. The charge effect is KNOWN. So the "compensating flux" reappears, and it diverges as m → 0.

## 6. Prior work

"Opened" means we read the paper's text. "Abstract" means we saw only the abstract, or an index page quoting it. "Secondary" means another paper's account.

| Source | What it has | Overlap |
|---|---|---|
| Swieca, Phys. Rev. D 13 (1976) 312 (secondary: Schroer, arXiv:0712.0371, opened) | A non-zero Maxwell-type charge implies photons; a massive "photon" needs zero charge | The charge half of Theorem 3, in full quantum field theory. **KNOWN**, and stronger than ours |
| Buchholz, Phys. Lett. B 174 (1986) 331 (secondary) | Gauss's law means charged states have no sharp mass | Background only |
| Benedetti, Casini, Magán, arXiv:2111.12089 (opened) | Free-graviton surface charges, including the Poincaré charges, whose fluxes are not gauge invariant | Our surface term is theirs. Our tide reading uses curvature, but only for the l = 0 energy |
| Benedetti, Bueno, Magán, arXiv:2305.13361 (abstract) | Higher-curvature gravities keep the same number and type of charges as Einstein gravity | **KNOWN** support for the R² row |
| Benedetti, Casini, Magán, arXiv:2205.03412 (partly opened) | Weinberg-Witten from generalised symmetries: a purely local theory with a stress tensor cannot have a graviton | Close cousin of Theorem 5 |
| Weinberg and Witten, Phys. Lett. B 96 (1980) 59 (index only) | Limits on massless particles | Not relied on |
| Hinterbichler, Hofman, Joyce, Mathys, arXiv:2205.12272 (partly opened) | Spectral proof that suitable conserved two-column currents force a massless mode, applied to linear gravity | **Closest to Theorem 3.** They assume the currents; we ask for a reading |
| Marolf, arXiv:0808.2842 (opened) and gr-qc/9510023 (abstract, introduction) | The gravitational Hamiltonian is a boundary term, so outside fields store information in a way local theories cannot; mass superselection | Theorem 5 is **KNOWN** in substance |
| Laddha, Prabhu, Raju, Shrivastava, arXiv:2002.02448 (abstract) | All information on massless excitations is available near the past end of null infinity | Much stronger claim, with gravity assumed |
| Donnelly and Giddings, arXiv:1805.11095 (partly opened) | At leading order, outside measurements see only total Poincaré charges | The "nothing else leaks" half of Theorem 2. **KNOWN** |
| Blasi and Maggiore, arXiv:2207.05956 (abstract) | The general action with δh = ∂_μ∂_νλ is a fracton part plus Fierz-Pauli | Our two-coefficient family. **KNOWN** |
| Deruelle, arXiv:1104.4608 (opened) | Nordström's theory obeys the strong equivalence principle | Supports section 4 |
| Boulanger et al., hep-th/0007220 (opened); Wald, PRD 33 (1986) 3613; Weinberg, Phys. Rev. 138 (1965) B988; Deser, gr-qc/0411023 and arXiv:0910.2975; Padmanabhan, gr-qc/0409089 (abstracts) | Section 4 | **KNOWN** |
| Krauss and Wilczek, PRL 62 (1989) 1221 (secondary); Deser, Jackiw, 't Hooft, 1984 (abstract) | Discrete charge; 2+1 gravity | **KNOWN** loopholes |
| Dvali, Gabadadze, Porrati, hep-th/0005016 (abstract); Dolgov et al., hep-ph/0210267 (search extract) | 4D gravity at short range, 5D at long range; charge violation gives longitudinal emission enhanced by powers of E/m | **KNOWN** |
| GWTC-3, arXiv:2112.06861; Will, arXiv:1403.7377 (opened) | m_g ≤ 2.42×10⁻²³ eV; Cassini γ | Inputs |

The photon mass of 10⁻¹⁸ eV is a round figure quoted as the Particle Data Group limit in arXiv:1209.4907 (seen in a search result). The table scales as m².

We found no earlier example of the (R/τ)² statement (Theorem 4) or of the reciprocity wording, but this was about a dozen searches on 29 December 2026, not the full search the repo requires. The virial theorem and von Laue's theorem are old, so Theorem 4 may well be known in other words.

## 7. Verdict

* **Best single statement.** For finitely many linear, Lorentz-covariant fields coupled only to the stress tensor in 3+1 flat space, an outside shell can hold an exact, finite-time record of the energy inside if and only if one of the fields is a massless graviton. A record that is only eventually right needs just a massless scalar, with error of order (R/τ)².
* **Hypotheses.** Those listed under Theorem 3. Lorentz covariance and "3+1" are both essential: we have counterexamples without either.
* **Weakest step.** The coupling to T alone, with a finite number of fields. It puts energy in by hand, and it excludes continua, which every interacting quantum theory has. The helicity ≥ 3 case is only a sketch.
* **Is it circular?** V1 mostly is: "the shell reads the total exactly" is an integrated Gauss law. The non-circular content is that covariance turns it into a massless spin-2 particle. V2 is not circular, and it does not give spin 2.
* **What it rules out.** (1) Deriving gravity from "energy leaves a lasting outside record" if "lasting" means eventually or approximately. (2) Deriving *general relativity*, rather than "some massless graviton", from any version here. (3) Scalar, massive or vector mediators as *exact* energy recorders under these hypotheses. (4) Strictly local interior observables alongside an instantaneous operator record of energy.
* **Labels.** Theorems 1, 2, 4: PROVED. Theorem 3: PROVED for helicity up to 2, sketch above. Theorem 5: PROVED and KNOWN. The multi-mass errors: NUMERICAL. "Energy records single out general relativity": **FALSE**. "A scalar can never record energy": **FALSE**.

**What it leaves open**

* Does Theorem 3 survive a gapless continuum, as in interacting quantum theory? Swieca's theorem suggests a route: is there a proof that a non-zero energy flux operator forces a massless spin-2 state, with no Lagrangian?
* Is the instantaneous, all-regions version the right physical demand, or only a convenient one? A reason to need it, such as causality for a second observer who acts before the scalar's average settles, would remove most of the circularity.
* What does the best multi-mass or DGP record cost in noise? That would say whether an approximate record bounds anything in practice.
