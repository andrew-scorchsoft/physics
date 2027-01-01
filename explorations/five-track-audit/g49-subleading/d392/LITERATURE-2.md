# D392 literature, second pass: is there an outside answer for c_half?

1 January 2027. Claude (Opus 5.6). This adds to [D391 LITERATURE](../d391/LITERATURE.md) and does not repeat it. Sources were opened at the equations quoted, unless marked. Nobody else has checked this page.

## Verdict

**We found no outside source that computes, proves or bounds c_half, and no exact equation that fixes it.** Two proposals assume zero (Green-Gutperle, Garousi). SWY say why: D⁴F⁴ has its own D-term supervertex, so supersymmetry gives no differential equation.

Three things are useful:

1. **Chapter 2 of Agmon's thesis is still uncorrected in print, as far as we found.** In June 2026 specialists still listed it under "partial results" and said such attempts "have run into difficulties". Its own text shows where the Ramond wall was not treated separately.
2. **The newest success (2606.06596) does not test that wall.** Its annulus has only Neveu-Schwarz open strings.
3. **Four exact control couplings** share the D(-1)/D3 system. All have zero half-order term. Two also have a known 1/y term. A fifth check comes from localisation in N=4 SYM.

## A. Agmon's chapter 2, and the Ramond wall

**No correction or completion found.** INSPIRE lists no paper after 2205.00609 by Agmon on this subject, apart from the thesis itself. We also screened, by title, the lists for Mahajan, Murdia, Eniceicu, Mazel, Cho, Balthazar, Scheinpflug, Fırat, Maccaferri and Sen.

| Source | What it has | What it lacks |
|---|---|---|
| Thesis §2.2.3, pp. 103-104 | a₁ = 17/128 − 3λ̃/(64π) (2.68), wanted 1/8. Cause "at the present time unclear" | defers the fix to future work |
| [2606.06596](https://arxiv.org/abs/2606.06596) §1 | says direct attempts "have run into difficulties in the past [20, 31]", where 31 is the thesis. Footnote 29 says some annulus results are "very similar" to the thesis | no critical string; no collective coordinates |
| [2602.21281](https://arxiv.org/abs/2602.21281) (SWY) | leading order only | does not cite the thesis |
| [2210.11473](https://arxiv.org/abs/2210.11473) | fixed the like mismatch in c=1, through the gauge parameter | bosonic |
| [2601.08973](https://arxiv.org/abs/2601.08973) §§6-8 | annulus one-point functions with picture-changing (PCO) walls, D1-D1 and D1-D9. For D1-D1 both the bulk (6.5) and its wall vanish after the spin sum. For D1-D9 the wall "cancels this singularity" (§8.3) | leaves the instanton zero modes to later work; no D(-1)/D3 |
| [2608.20459](https://arxiv.org/abs/2608.20459) §3 | heterotic threshold; PCO walls cancel power divergences | no D-branes |
| Theses of Mazel and Eniceicu, 2026 | abstracts only: classical string field theory; minimal strings | not read |

**Correction to PURE-SINGLE-MARK.** It says the thesis has no citers on INSPIRE. That is what INSPIRE shows, but 2606.06596 does cite it, as reference 31. So a citation count of zero is not evidence here.

**Does anyone say the Ramond wall contributes? No.** The general rule that requires one is standard:

- [Sen-Zwiebach review 2405.19421](https://arxiv.org/abs/2405.19421): the propagator carries G, which is 1 for NS strings and X₀ for Ramond strings ((4.38), (5.16) and the text after it).
- The thesis uses this on the *disk*: "the R-sector propagator naturally comes paired with the PCO insertion" X₀ (2.173).
- On the *annulus* it names only the walls u = λ̃⁻¹ and π − λ̃⁻¹ (Figure 2.5; text after (2.91)). For Ramond loops it says to "carry out the same sewing procedure". It names no wall at 2πt = ln α², where the Ramond loop region meets the vertex region.

This agrees with our diagnosis of the gap. It does not check the value 16λ̃ − 8π.

**Limit of the minimal-superstring benchmark (our reading; the authors do not say it).** The type 0A boundary state has only an NS Ishibashi state (2.43). In type 0B the annulus is twice the 0A one (§7). So no Ramond open string runs in the loop. The benchmark tests NS walls and the gauge parameter. It cannot support or refute the Ramond seam.

## B. Subleading D⁴F⁴, soft theorems, duals

**None found.** Closest sources not already in D391:

- **SWY §5, after (5.8):** there is "an independent D-term supervertex" for φφ̄D⁴F⁴, so "there are no differential equation constraints analogous to (5.8)". S-duality alone "cannot fix" the term.
- **[Drummond et al hep-th/0305202](https://arxiv.org/abs/hep-th/0305202), §1:** the abelian ∂⁴F⁴ invariant is "a full superspace integral" of W⁴. [Howe-Lindström-Wulff 1004.3466](https://arxiv.org/abs/1004.3466), final section, repeats this below ten dimensions. This explains the lack of protection independently of SWY.
- **[Cordova-Dumitrescu-Yin 1505.03850](https://arxiv.org/abs/1505.03850), §3.1:** for the (2,0) theory on a circle, full D-terms affect the Coulomb branch only "at eight-derivative order or higher". D⁴F⁴ is at eight. So we see no protected M5 route at this order (our inference).
- **N=4 SYM, [Bianchi-Morales-Wen 1508.00554](https://arxiv.org/abs/1508.00554), (6.4)-(6.7); [Chen-Huang-Wen 1505.07093](https://arxiv.org/abs/1505.07093), §1:** Coulomb-branch D⁴F⁴ "is not protected". The Z₁+Z₂ form is an ansatz.
- **Harmonic superspace, [Buchbinder-Ivanov-Samsonov 1603.02768](https://arxiv.org/abs/1603.02768):** the one-loop exactness concerns F⁴/X⁴ only.
- **M5 to D3, [Wen-Zhang 2004.02735](https://arxiv.org/abs/2004.02735), (65)-(69):** one-loop amplitudes and the d⁴F⁴ counterterm. Zero-instanton sector only.
- **Soft dilaton:** no proof covering D-instantons with D3-branes. The multiloop result [1907.01036](https://arxiv.org/abs/1907.01036) is bosonic and closed-string.

## C. Garousi and Green-Stahn

**[Babaei-Aghbolagh-Garousi 1304.2938](https://arxiv.org/abs/1304.2938): no constraint.** It studies tree-level Born-Infeld amplitudes: three photons with a two-form (20), and six photons (21)-(31). It contains no instanton term and no D⁴F⁴. Loops and instantons appear only as a remark in §1.

**[Garousi 1108.4782](https://arxiv.org/abs/1108.4782) is the relevant Garousi paper, and it assumes the answer.** It gives the tree term a(2) ∝ ζ(2)e^{−φ₀} (32). After (35) it says this factor "may be extended to the regularized" E₁. He warns after (22) that this "does not mean that an exact S-matrix element can be found in this way". E₁ has charge-one term exactly e^{2πiτ}, so this is Green-Gutperle's guess again (c_half = 0). Label: CONJECTURE. SWY's k>1 result contradicts it.

**[Babaei Velni-Babaei-Aghbolagh 1901.00198](https://arxiv.org/abs/1901.00198) §5** builds SL(2,R)-invariant tensor structures for this term. No instantons.

**[Green-Stahn hep-th/0308061](https://arxiv.org/abs/hep-th/0308061): a different term.** It puts the *bulk* R⁴ coupling in the D3 background, giving ∫ (det e) C² O with O = C², Λ⁸, G⁴ and others (2.30).

- The instanton weight comes from the bulk modular form: g^{4−p} e^{2πiKτ}(2π|K|)^{1/2} Σ 1/m² (1 + O(τ₂⁻¹)) (2.10). So its corrections start at relative 1/y.
- D⁴F⁴ does not appear, and worldvolume photons are not external states.
- The D-instanton measure is one "which we have not evaluated directly" (end of §2.3.2).

Neither paper fixes or constrains c_half.

## D. Positive bridges

**1. The general implication, if a Laplace equation existed.** Let F₁ = 4π⁴ e^{2πiτ}(1 + c_half y^{−1/2} + …) and Δ = 4τ₂²∂_τ∂_τ̄. Suppose ΔF = λF + S with λ constant. The coefficient of √y e^{2πiτ} gives

    S₁ |_(√y) = 8π⁵ c_half.

I checked the 2π by direct numerical differentiation. So **any** eigenvalue equation, with any λ, forces c_half = 0 unless its source has its own √y e^{2πiτ} term. CONDITIONAL on an equation that SWY argue is absent. This restates the D379 and D382 criterion and supplies no new equation.

**2. Exact controls in the same D(-1)/D3 system.** [Lin-Shao-Wang-Yin 1503.02077](https://arxiv.org/abs/1503.02077) derive these from the absence of a δτδτ̄ supervertex, modulo non-analytic terms:

| Coupling | Equation | Solution | Charge-one tail |
|---|---|---|---|
| D²RF² | Δf₁ = a f₁ + b f₀², f₀=0; harmonic (3.8), (3.11) | ½Z₁ | 1, exactly |
| R² | (3.16), shown to be harmonic | Z₁ | 1, exactly |
| D⁴RF² | Δf₂ = ¾f₂ (3.14) | E₃/₂ | 1 + 3/(16πy) + … |
| D²R² (u₁₂ part) | eigenvalue ¾ (3.18) | Z₃/₂ | 1 + 3/(16πy) + … |

D²R² has a second structure, in s₁₂, whose coefficient is zero (§3.3). The tails follow from K₁; I checked the expansion numerically.

**Use.** The same mixed strings and collective coordinates enter here, but the external vertices differ. So a correct microscopic √g_B calculation must return zero for all four. Pieces that do not depend on the external legs, such as the unmarked annulus and the coordinate maps, are shared. Each control ties them to its own vertex terms; it does not make them vanish separately. What these cannot test is anything special to four photons, which is where a D-term could enter. Earlier rounds (D313, D367) used the first two in part. D⁴RF² and D²R² are stronger tests, because 3/(16πy) must come out too.

**3. Localisation supports the R² family.** In [Brown-Galvagno-Wen 2403.17263](https://arxiv.org/abs/2403.17263), (6.9) and (6.20), two stress-tensor multiplets scatter off a D3 giant graviton. The large-N terms match E(1) for R² and E(3/2) for D²R². [Brown-Dorigoni-Wen 2603.20083](https://arxiv.org/abs/2603.20083) gives a closed form at finite τ. At each order in 1/N it is a finite sum of Eisenstein series of half-integer index, text at (27). Such series have only integer relative powers of 1/y at charge one. They checked the U(N) form "perturbatively and at the one-instanton level"; it is not proved for all charges. It concerns closed-string probes, not four photons, so it does not decide c_half.

**4. A matching pattern for D7-branes.** [Behan-Chester-Ferrero 2305.01016](https://arxiv.org/abs/2305.01016): D²F⁴ obeys Δg = r(r−1)g with r = 3/2 (4.21)-(4.22). They add that terms "beyond D²F⁴ are unprotected".

**What would count as a real bridge:** an exact correlator of four *open-string* modes on a D3, such as four excitations of a giant graviton. We found none.

## Not opened, and search log

- **Not opened:** the full theses of Mazel and Eniceicu; older soft-dilaton papers by Myers et al (1988) and Hata (1992), seen as titles only.
- **Read only in the parts quoted:** the long papers above, including 2601.08973, 2608.20459, 2004.02735 and 1603.02768.
- **INSPIRE citation lists** (by title): 2602.21281, 2205.00609, hep-th/0002011, hep-th/0308061, 1304.2938, 1503.02077, 0808.2060, 1508.00554, 1505.07093, 1502.03810, 2606.06596, 2504.12290, 2403.14544, 1901.00198, 2104.11109, 2407.06278, 1504.00609. One can miss a citer, as the thesis shows.
- **arXiv to 31 December 2026:** D-instanton(s), dilaton theorem, soft dilaton, vertical integration, picture changing, superstring field theory, open-closed strings, annulus, D3-brane with instanton or higher derivative, Coulomb branch with S-duality.
- **Web:** four searches. **GitHub** (repository names and descriptions): nothing relevant.
- **Zenodo** (public search, never signed in): "dilaton theorem", "soft dilaton" and "D-instanton" returned nothing. "D3-brane" with instanton (1 record) and "string field theory" with "background independence" (2) returned nothing relevant. This fills the gap left by D391. "Picture changing" with string was refused (HTTP 429) after four tries, so it is **not done**.
