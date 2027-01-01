# D391 literature: does an existing theorem decide c_half?

1 January 2027. Claude (Opus 5.6). Sources were opened unless marked "abstract only" or "title only". Nobody else has checked this page.

## Verdict

**No theorem or calculation we found decides c_half, either way.** The closest candidate would be an open-closed type II background-independence or dilaton theorem that holds with a D(-1) and a D3 present, plus the axion shift. Its authors list each missing piece as open. Supersymmetry does not fix it either: the D⁴F⁴ coupling is unprotected. We found no earlier calculation of the relative √g_s term (searches at the end).

Three findings bear directly on D379's premise "ordered insertion = derivative":

1. **A known exception.** The zero-momentum type II dilaton already fails naive Euler counting at one loop, through superghost zero modes and vertical integration (Sen 2607.12031).
2. **An unresolved mismatch.** For a *pure* D(-1), the single-insertion constant was computed in string field theory and does not match the value the soft relation needs (Agmon's 2023 thesis). We had cited this thesis for its Jacobians but not for this.
3. **A success, without collective coordinates.** In the minimal superstring, insertion = derivative does hold at the first subleading instanton order (2606.06596).

## 1. The D⁴F⁴ coefficient

| Source | What it says | Status |
|---|---|---|
| Green-Gutperle hep-th/0002011, (1.1)-(1.2), intro, §5 | Proposes h = log\|τ₂η⁴\|, which "has the property that the leading instanton contributions are actually exact". The intro says it "remains a conjecture". Absolute normalisation "we have not determined" | CONJECTURE of c_half=0. Already fails at k>1 (next row) |
| Sen-Wang-Yin 2602.21281 (SWY), (1.3), (3.16), (4.24), §5 | Leading term for every k. Agrees with Green-Gutperle at k=1, not at k>1. D⁴F⁴ "is not subject to any known non-renormalization property". "There is an independent D-term supervertex that gives the φφ̄D⁴F⁴ coupling", hence "no differential equation constraints analogous to (5.8)" | KNOWN, leading order only |
| Lin-Shao-Wang-Yin 1503.02077, (3.8), (3.11), (3.16) | D²RF² and R² coefficients are harmonic up to the modular anomaly. D⁴F⁴ is not treated | KNOWN, other couplings |
| Compagnin-Schachner 2612.31208, §5.2 after (5.10) | They "leave the modular completion of (3.21) undetermined" for the four-photon term | KNOWN gap |
| Compagnin et al 2612.27028, §3.3 | SWY "probes a different sector" from the protected couplings they derive from M5-branes | KNOWN gap |
| Bianchi-Morales-Wen 1508.00554, (6.5)-(6.7) | The non-abelian Coulomb-branch analogue has a conjectured completion containing an s=2 Eisenstein series, whose instanton terms carry 1/τ₂ corrections | Analogue: matching the leading instanton term does not show exactness |

All four INSPIRE citers of SWY were opened. None gives a subleading D⁴F⁴ term. Basu 0808.2060 treats two-graviton D^{2k}R² couplings, not D⁴F⁴.

## 2. What is proved about the dilaton and background independence

"Out" means outside the stated hypotheses. It does not mean false.

| Result | Hypotheses | D-branes | NSNS superstring dilaton | Boundary-changing / Ramond open legs | Off-shell hard legs | Instanton sector |
|---|---|---|---|---|---|---|
| Sen-Zwiebach hep-th/9307088, 9311009 | bosonic closed, nearby marginal CFTs (only abstract and TeX source seen for 9307088) | out | out | out | in | out |
| Bergman-Zwiebach hep-th/9411047 §4, §8; Rahman-Zwiebach hep-th/9507038 | bosonic closed quantum action; ghost-dilaton shifts κ | out | out | out | in | out |
| Belopolsky hep-th/9703183 (6.1.5)-(6.1.13) | closed surfaces in super-moduli language, factor 2−2g−n | out | **in** | out | out | out |
| Zwiebach hep-th/9705241 §9, (9.2)-(9.9) | bosonic open-closed. "Preliminary analysis": needs an open-string shift and a disk cosmological term | sketch | out | out | sketch | out |
| Sen 1711.08468 §3, §6 | closed heterotic and type II; NSNS matter marginal operator; first order in λ; 1PI equations of motion | out | only as a matter operator, not the ghost-dilaton | out | in | out |
| Mamade 2612.39804 §§2-4 | on-shell bosonic closed amplitudes; superstring "up to complications related to PCO insertions" | out | partial, caveated | out | out | out |
| Fırat 2612.39791, (20)-(21) | bosonic closed identity; open-closed version stated with factor 2−2g−n_c−b−n_o/2 | stated only | "presumably" | not discussed | fibre identity, not an action theorem | out |
| Sen 2407.06278, (2.6), (2.8), (3.1), (4.3) | quantum BV equation for the multi-instanton effective action | in | no dilaton statement | general open strings | in | **in** |

The open gaps, in the authors' words:

- **Dilaton.** Sen-Zwiebach review 2405.19421, §10 item 6: the dilaton theorem "has not yet been extended to open-closed theories, and heterotic and type II closed strings". §5.7 covers bosonic closed strings only.
- **Open-closed background independence.** Moosavian-Sen-Verma 1907.10632, §1: "another feature of the theory that we would like to prove". It is "expected to be more complicated" because the D-brane system must be deformed too.
- **RR backgrounds.** Mamade-Zwiebach 2506.00120, §6 items 5-6: background independence "does not work for the action", only for the equations of motion. The RR case "would be desirable (although challenging)".

**Why this is more than a formality.**

- **Sen 2607.12031** (abstract, §§2-3) finds one-loop dilaton × Euler-density terms "in apparent violation of the soft dilaton theorem". He traces them to superconformal ghost zero modes and vertical integration. Liu et al 2612.39447 support the IIA term from eleven dimensions. Mamade (§4) says the odd-odd torus one-point result was "inconsistent with the dilaton theorem". This does not show a failure on D(-1)/D3 annuli. It does show that Euler counting alone is not evidence there.
- **Maccaferri-Ruffino-Vošmera 2408.00658**, (1.8), (1.10), bosonic disk: a matter deformation shifts the string coupling at second order even with no ghost-dilaton switched on. Two insertions therefore need the same coupling convention as F_yy.
- **Belopolsky-Zwiebach hep-th/9511077**: the matter dilaton shifts the coupling too, and the graviton trace is trivial only in an enlarged complex. Our variation holds the Einstein scale fixed, so it mixes both.

**The soft relation is an input, not a theorem, in the D-instanton papers.** Agmon et al 2205.00609, (3.9), use δτ → covariant τ-derivative as "well-known soft behavior". Their own SFT check covers only the two-disk constant (§6.4). LSWY also assume it for branes. Di Vecchia et al 1610.03481 prove a superstring dilaton soft theorem for closed-string *trees* only.

## 3. The single-insertion mismatch in pure D(-1)

Agmon, *D-instantons and String Field Theory* (Harvard, 2023), writes the next-to-leading constant as C₁(N) = a₀N(N−1)/2 + a₁N + a₂ (1.11).

- The soft recursion is C₁(N+1) − C₁(N) = (4−N)/32 (1.96). Matching it to (1.11), which I re-did by hand, needs **a₀ = −1/32 and a₁ = 1/8**.
- a₀, from the disk with two insertions, comes out right: (2.40).
- a₁, from the annulus one-point function plus collective-coordinate Jacobians, comes out as **17/128 − 3λ̃/(64π)** (2.68). λ̃ is an unphysical vertex parameter and should cancel. I re-added the pieces (2.45), (2.51), (2.58) and (2.65): they do give 16π − 6λ̃ (2.66).
- The thesis says it is "at the present time unclear" whether this is "a mistake in our calculations or a sign of some missing logical piece" (§2.2.3). He names the indirect use of open-string background independence as one possible cause.

Label: **OPEN**. It is not evidence that c_half ≠ 0: a λ̃-dependent answer is incomplete, not a physical violation. But A_d in D389 is the same kind of object, with D3 boundaries added, so its constant cannot be taken from the pure D(-1) literature. We found no later resolution among the 35 citers of 2205.00609, which were screened by title.

**The contrast.** Barman et al 2606.06596, (3.5)-(3.6) and (3.11)-(3.12), compute the disk two-point and annulus one-point functions with full vertical integration, and match the derivative of the instanton amplitude. Their ZZ instantons "have neither bosonic nor fermionic collective coordinates". They name fermionic zero modes as the remaining subtlety for critical strings. There are no boundary-changing operators in their case.

## 4. Axion shift

**Asserted from general principles; we found no SFT proof.**

- Sen 2104.11109, after (1.2): the dependence on a follows "by exponentiating the disk one point function of the RR scalar field since that is the only amplitude that involves a and not its derivative". In §4 the factor "follows from general considerations", and its phase can be absorbed in a shift of a.
- 2205.00609, (2.37)-(2.42): the zero-momentum axion one-point function is "strictly speaking… ill-defined" in the (−½,−½) picture. They define it by displacing the instanton.
- Berkovits-Zwiebach hep-th/9711087 and 2506.00120 §3.2: zero-momentum RR cohomology depends on the picture.
- Cornalba et al hep-th/0209164: a constant RR potential C^{(p−1)} next to a Dp-brane sources an open-string tadpole. For a D3 that is C₂, not C₀, so it is a caution rather than a counterexample.

D389's axion-charge condition is standard and physically well motivated. It should stay labelled **CONDITIONAL**: no contact terms from a zero-momentum RR insertion on D(-1)/D3 boundaries.

## 5. Protected routes

None fixes D⁴F⁴. Two nearby families help as controls:

- **Harmonic D3 couplings.** D²RF² and R² have one-instanton terms with *no* power corrections, a consequence of the harmonic equation (KNOWN). Their microscopic √g_s term must vanish. Any method applied to D⁴F⁴ should reproduce that first.
- **Exact correlators** (abstracts only): giant gravitons 2403.17263, 2603.20083; D7 gluons 2305.01016, 2510.27594, 2612.02647; line defects 2305.08297. They concern other observables. None is the four-photon amplitude on a single D3.

## 6. Which hypothesis needs checking

If one wanted an existing proof to extend, check these in order:

1. Are PCO choices on the D(-1)/D3 annulus compatible at every boundary of moduli space, with R-sector superghost zero modes included, or does vertical integration leave a finite constant?
2. Does the change from open-string modes to true collective coordinates cancel all vertex parameters in the *single*-insertion term?
3. Does Fırat's −n_o/2 counting survive when the open legs are boundary-changing Ramond operators?
4. Is the constant RR shift free of contact terms in the chosen picture?

## 7. Positive bridges

- **Minimal superstring** (2606.06596): a worked template for PCO walls on the annulus one-point function. Transfers locally; lacks zero modes and mixed boundaries.
- **Agmon thesis ch. 2**: the same diagrams with zero modes. Its λ̃ failure is a ready-made regression test.
- **Patch-by-patch SFT** (Kim 2601.08973, abstract only): D1-D9 annuli, where a divergence from naive PCOs "is canceled by vertical integration". This is a mixed-boundary example with the same number of mixed directions (eight) as D(-1)/D7, not the four of D(-1)/D3.
- **Super-moduli dilaton theorem** (Belopolsky): avoids PCO walls. Extending it to surfaces with boundary would answer question 1.
- **Sen's BV action** (2407.06278): organises a fixed-charge proof, if someone supplies the dilaton generator.
- **Modular unfolding** (Mohseni 2611.13086): recovers g_s^(-1/2) and constant instanton prefactors for D⁶R⁴ without differential equations. It needs the complete low Fourier modes, which we lack for D⁴F⁴.

## Search log (to 1 January 2027)

- **INSPIRE citation lists**, screened by title, closest opened: 2602.21281 (4), 1503.02077 (24), hep-th/0002011 (87), 2205.00609 (35), 1711.08468 (41), 1907.10632 (39), hep-th/9411047 (80), 2506.00120 (18), 2607.12031 (7), 2606.06596 (2), 2408.00658 (2), 2612.39804, 2612.39791. Title searches: dilaton theorem, ghost dilaton, D-instanton (2024 on), D3-brane (2025 on), axion, soft, Ramond-Ramond.
- **arXiv abstracts**: D-instanton with D3-brane / string field theory / subleading / soft / heterotic-type I threshold / axion+Ward (0 hits) / Ramond-Ramond+vertex operator (0); ghost dilaton; dilaton theorem; background independence with superstring or D-brane; open-closed superstring field theory; vertical integration; soft theorem with D-brane; integrated correlator with D3-brane; Born-Infeld+S-duality (0).
- **Web**: five searches on the same questions.
- **Zenodo public records and GitHub repositories**: partial only. Zenodo searches for "D-instanton", "D-instantons", "D-instanton" with "D3-brane", and "string field theory" with dilaton returned nothing relevant; "dilaton theorem", "D4F4", and "background independence" with "string field theory" were refused by its rate limit (HTTP 429) on every try, including a final retry of the first two, so they are **not done**. GitHub repository-name searches found only SWY's own notebook.
- **Not read**: Garousi 1304.2938 (title only), Green-Stahn hep-th/0308061 (downloaded, not read). Title screening can miss a remark inside an unrelated paper.
