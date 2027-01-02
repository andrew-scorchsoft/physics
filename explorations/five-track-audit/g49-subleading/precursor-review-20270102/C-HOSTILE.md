# C-HOSTILE: hostile referee report on the mixed M5 cut manuscript

Manuscript: [M5-MIXED-CUT-PAPER-DRAFT.md](../d414/M5-MIXED-CUT-PAPER-DRAFT.md), as on `main` at 9f4b1010. Referee: Claude, 2 January 2027. **Not blind**: I read the manuscript, D413, D414 and D416 first. I did not read the blind agent's report. No specialist has checked this.

**Verdict: REPAIRABLE.** I tried to break every displayed equation. The central numbers survive: `N_full/N_sc`, the sector table, 30, 70, `V/(24 pi)`, the boxed Fourier coefficient and the LSWY limits. One sentence is false as written (self-duality of the "covectors"), one argument the result needs is missing (why `[s^2]` is fixed by the cut), one regulator claim is not proved by the text given, several numerical claims have no script, and the interpretation of section 7 and of the modular dependence is overstated. None of the maths renders on GitHub.

Scripts, all exit nonzero on failure, about 5 seconds together: [c_components.py](c_components.py), [c_superspace.py](c_superspace.py), [c_normalisation.py](c_normalisation.py). The three cited scripts (D413, D414, D416) also run and pass.

## What I confirmed independently

| Claim | Status | How |
|---|---|---|
| `C = g - 4k + O(h^4)`, `H = 4h`, `delta C = -HH/4` | KNOWN | Gibbons-West (5)-(12), (28) and arXiv:1001.0906 (8)-(14), re-expanded using `k^2_mn = g_mn k^2/6` |
| `K = -8uu`, `eps:K = -32`, null transverse graviton | PROVED, and NUMERICAL | full index sums |
| scalar bubble `1/(1920 pi^2)`, its cut, `m^2` derivative | PROVED | moment `2 eps:K/(4t^2)`, redone by hand and in sympy |
| projected Ward kernel is one-dimensional | NUMERICAL (exact linear algebra at one frame) | eight operators on the 256-dimensional two-leg space; exactly one zero mode, `prod(eta_l + i eta_l')` |
| external selection is a single Grassmann component | NUMERICAL | `H1`, `H2` map to rank-one bispinors `aa`, `bb`, and `a^b` is proportional to `u` |
| HSW vertex = `T_uu` insertion, all states | scalars and fermions KNOWN from Gibbons-West (61), (72); tensors NUMERICAL | see below |
| sector weights `5`, `20/b^2-8`, `30/b^4-20/b^2+3`, total `30/b^4` | NUMERICAL, no superspace used | explicit Dirac spinors, Proca vectors and 6D chiral tensors |
| sharp-cutoff integrals, `16/15`, transforms, decay | PROVED | sympy, plus exact transform below |
| `2 sigma_-1`, `(V/2pi) sigma_-1`, `V/(24 pi)`, 70 | PROVED | Poisson integral; also a brute lattice sum with a sharp cutoff |
| dictionary, `V_E/(12 pi alpha')`, LSWY ratio, limits `4` and `10 sqrt2/3`, SWY `pi^2/24` | PROVED or NUMERICAL | sympy and mpmath, source equations opened |

### Is the relative sign of the sectors physical?

Yes. With `v = conj(u)` the cut is `sum |<l l'|T_uu|0>|^2`, a norm, so every sector must be non-negative. I computed it with explicit polarisations and no crossing phase:

- four Dirac fermions per complex scalar give `4(r-2)`, with `r = W/x0 = s/q_perp^2`;
- a complex Proca vector, and separately the three 6D chiral tensor states at generic KK momentum, give `(r-2)^2 - 1`.

Since `q_perp^2 <= s/4`, `r >= 4` and all sectors are positive. A wrong fermion phase would give a negative fermion term and is excluded.

### Is the tensor part of the nonlinear vertex really a stress insertion?

This is the one step that `C^{mn}` alone does not give, because `C` also fluctuates when the loop field is a tensor. I used the quartic term `T_mn T^mn/12` for `T_mn = H_mab H_n^ab/4`. The `1/12` is fixed by reducing to DBI, where it becomes `T4^2/8`. For `H1`, `H2` and any two on-shell self-dual tensors the three channels obey `T12.T34 = T13.T24 = T14.T23`, so the vertex is exactly `(1/2) T12.T34`, the same coupling as the scalars, and is proportional to `<a b c d>^2`. This supplies the component derivation the manuscript lists as outstanding (sections 4 and 9), up to the absolute coupling, which the next paragraph supplies.

### An absolute test the manuscript could make and does not

The manuscript says its coefficients "do not fix the absolute coupling". In the minimal EFT they do, and the test is passed. Write the scalar fluctuation action as `(T3/2)(g - h - K4)^{mn} d_m phi d_n phi`. The classical cross term is `-(T3/2) h:K4`. The one-loop cross term is `-I_full/2` with `N = (h:K4) s^2/4`. So

`loop/tree = s^2/(64 pi^2 T3) * sum(-log m^2)`.

With `T3 = y/((2 pi)^3 alpha'^2)` and the Kronecker limit formula:

- the perturbative part `pi y/3` gives the relative correction `pi^2 alpha'^2 s^2/24`, exactly the published disc ratio for one closed and two open strings, [2612.31208](https://arxiv.org/abs/2612.31208) (3.25), equivalently `zeta(2) t^2` in LSWY (3.9);
- charge `k` gives `pi sigma_-1(k) e^{-2 pi k y} t_E^2`, exactly LSWY's `f_1` in (3.11).

`N_full` was derived without either input, so this is a real check of the factor 30 and the `1/64 pi^2`. It is not new physics: LSWY already fix `f_1`. It uses string-frame momenta with `T5 V = T3`, as in the manuscript's dictionary.

## Defects, ranked

### 1. Missing argument: why the cut fixes `[s^2]` (section 5, lines 111-117). Major, fixable.

The text goes from "numerator reconstructed from the physical cut" to a Taylor coefficient and a box. Away from the cut the numerator is ambiguous, and a cut-free term is **not** automatically independent of `x`. For example `c s^2 sum log m^2` has no s-channel cut and has exactly the boxed Fourier mode, so it would change 30 to any number. "Local UV subtraction" does not exclude it. What excludes it is diagram structure plus degree counting, which appears only as one sentence in FULL-CUT.md. I checked the argument: on a flat background there is no cubic worldvolume vertex, so a bubble on an external massless leg (the one graph that could give `s^2 log m^2` with no `s`) is absent; and off-shell changes of the numerator cancel a propagator, leaving tadpoles of mass dimension at least two, which reach only `s^0` and `s^1`. Terms such as `s m^2 log m^2` do exist and do depend on `x`, but not at order `s^2`. At `s^3` and above the same holds.

**Replace lines 113-117 with:**

> The cut determines the numerator only on shell. Two numerators that agree on shell differ by \(A(\ell)(\ell^2+m^2)+B(\ell)((\ell+P)^2+m^2)\). Stripping \(\epsilon:K\), the leading vertices give a numerator of mass dimension four, so \(A\) and \(B\) have mass dimension at most two if they are polynomial. After cancelling a propagator these terms, and the \(hHH\)-two-field seagulls, are \(P\)-independent tadpoles of mass dimension two or four. They contribute \(s\sum_{a,b}m^2\log m^2\) and \(\sum_{a,b} m^4\log m^2\). These depend on \(\tau\), but they multiply \(s^1\) and \(s^0\), never \(s^2\) or higher. A term \(s^2\sum\log m^2\) with no \(s\)-channel cut would need a bubble on an external massless leg. There is none at this order, because the leading worldvolume action around a flat brane has no cubic vertex. What remains at order \(s^2\) is one mass-independent constant per mode, a local six-dimensional counterterm, which has zero winding and no nonzero shape Fourier mode. This assumes polynomial loop numerators, including for the chiral tensor, for which we have no covariant off-shell action here. With that assumption the nonzero-charge part of the \(s^2\) coefficient is fixed by the cut, and is that of
> \[
> [s^2]I_{\rm full}=\frac{\epsilon:K}{64\pi^2}\int_0^\infty \frac{dt}{t}\sum_{(a,b)\ne(0,0)} e^{-tm^2}.
> \]
> The massless mode is removed before the Taylor expansion. It is non-analytic in \(s\) and independent of \(x=\Re\tau\).

### 2. False as written: "covectors" (section 2, lines 29-34). Moderate.

With `e_i` read as covectors (components along `dx^i`), `eps_{012345}=+1` and output indices first, both `H_i` are **anti**-self-dual. They are self-dual when `e_a` are vectors whose index is then lowered with the mostly-plus metric, which is what the D413 script does. `c_components.py` asserts both statements. `K`, `s` and every ratio are unchanged.

**Replace** "Use the covectors" **with** "Use the vectors (all indices are then lowered with the mostly-plus metric, so \(p_1\) has covariant components \((-1,1,0,0,0,0)\); reading the \(e_i\) as covectors would make both forms anti-self-dual)".

### 3. The regulator claim is not proved by the text (abstract; lines 136-150). Moderate.

The text shows only that the `beta` and `beta^5` sharp-cutoff sums approach **each other**. It does not show that either approaches the proper-time answer, which is what "agree on this coefficient" says. True, and there is an exact proof.

**Insert after "displayed summable bounds hold uniformly over one modular period.":**

> The sharp-cutoff sum also converges to the proper-time result itself. Put \(G_R(m)=2(\operatorname{atanh}B-B)\). Since \(R\,\partial_RG_R=2(1-m^2/R^2)_+^{1/2}\), the \(\alpha=1/2\) case of the transform above integrates exactly to
> \[
> \widehat{G_R}(\xi)=\frac{4\pi}{|\xi|^2}\left(1-\frac{\sin(R|\xi|)}{R|\xi|}\right),
> \]
> and \(4\pi/|\xi|^2\) is the transform of \(-\log m^2\). The correction is bounded by \(4\pi/(R|\xi|^3)\), which is summable over the dual lattice.

### 4. Section 7 is oversold (title, abstract, lines 156-179). Moderate.

The comparison is set up correctly (same variable `t_E`, same order, ratio taken charge by charge), but the outcome is fixed by power counting. `V_E/alpha' = (V/l_P^2)^{3/2}/(2 pi)` is a formula in the authors' own UV-BENCHMARK.md. So `V_E -> 0` at fixed `y` is the limit `V << l_P^2`, where the M5 derivative expansion has no control. A one-loop coefficient with no Planck length must scale as `V` at this order, so it must vanish there. The bubble's own expansion stays valid (its KK gap grows); the omitted higher-derivative M5 and wrapped-M2 terms do not stay small. The mismatch shows that the bubble is not the full coefficient, which nobody would expect. It is not a surprise, not a "decisive" test, and not evidence against the leading result, which survives the same limit (see the absolute test).

**Retitle** "## 7. The next derivative: an expected limit of the effective theory". **Replace the last two sentences of line 179** ("Both the limiting size … string coefficient.") **with:**

> The two do not agree, and power counting says they should not. \(V_E/\alpha'=(V/\ell_P^2)^{3/2}/(2\pi)\), so the limit \(V_E\to0\) lies where \(V\ll\ell_P^2\) and the M5 derivative expansion is uncontrolled. A one-loop coefficient that contains no Planck length must be proportional to \(V\) at this order. The finite IIB coefficient must therefore come from terms the minimal theory omits, such as higher-derivative M5 operators and wrapped M2 states. The comparison shows that the bubble is not the complete next coefficient. It does not test the leading one.

**In the abstract replace** "exhibits a concrete failure of uniform extrapolation to the decompactification limit" **with** "shows, as power counting in the M5 effective theory predicts, that the minimal bubble is not the full next coefficient in the decompactification limit". **In line 158 replace** "it exposes the danger of extrapolating the cut identity" **with** "it shows where the cut identity stops being useful".

### 5. The modular function carries no information about the state sum, and its derivation is known (lines 119-134). Moderate.

Any bubble on the torus with a constant logarithmic coefficient gives `sigma_-1(k) e^{-2 pi k y}`, by the Kronecker limit formula. One scalar gives it with coefficient 1, the multiplet with 30. So this dependence tests nothing in sections 3 and 4; only the coefficient does. The paragraph is also the calculation in Bachas-Bain-Green (4.8)-(4.11), with the same `1/(128 pi^2)` and the same `sum 1/n`. The projected mixed cut is that two-graviton amplitude with one metric replaced by `K4`, and should be described so. The result is not circular: `sigma_-1` is derived, not inserted.

**Replace** "For clarity the nonzero charge extraction can be derived without assuming a known modular coefficient." **with** "The nonzero-charge extraction follows Bachas, Bain and Green, equations 4.8–4.11; we repeat it to fix normalisation." **Replace** "This recovers a known shape dependence in a specified finite EFT observable, not a new Eisenstein coefficient in full string theory." **with** "The function \(\sigma_{-1}(|k|)e^{-2\pi|k|y}\) is the same for any torus Kaluza–Klein sum with a constant logarithmic coefficient, including the single scalar. It therefore does not test the multiplet state sum. Only the prefactor does."

### 6. The closest prior work is understated (section 1, line 15). Moderate.

- [2612.31208](https://arxiv.org/abs/2612.31208) gives the covariant one-closed, two-open coupling at this order in (3.26), its disc ratio in (3.25), and its modular completion in (5.10). It says the predicted modular dependence of "the coupling of one graviton and two photons" agrees with LSWY. That is this manuscript's observable. Citing "section 5.2" as curvature prior art hides it.
- [Wen-Zhang](https://arxiv.org/abs/2004.02735) (80) already has the angle-independent `s^2` bubble numerator at arbitrary KK mass from the same gluing. Here one of the two supervertices is replaced by the stress form factor.

**Replace** "In particular the modular coefficient of the leading protected interaction is known." **with** "In particular the mixed coupling studied here is known. Equation 3.26 of arXiv:2612.31208 gives the covariant coupling of one bulk field to two worldvolume fields, equation 3.25 its disc normalisation, and equation 5.10 its proposed modular completion, which agrees with Lin, Shao, Wang and Yin. Equation 80 of Wen and Zhang already shows an angle-independent \(s^2\) bubble numerator at arbitrary Kaluza–Klein mass when two leading supervertices are glued."

### 7. Claims with no script (lines 93 and 197). Moderate.

No script in the repository contains the "independent exact rank-two calculation on 25 integer matrix fixtures", or the log-time quadrature at `(0.2,1,1)`, `(0.8,1.5,2)`, `(3,0.75,6)` "below 10^-30". The cited D416 script only prints `1/(24 pi)`; it does not integrate anything for this paper. Delete both, or point to the new checks.

**In line 93 replace** "An independent exact rank-two calculation on 25 integer matrix fixtures checks the null and transversality conditions and both contraction identities." **with** "The ratio \(W/x_0=s/q_\perp^2\) is checked with explicit Dirac, Proca and six-dimensional tensor polarisations in [c_components.py](../precursor-review-20270102/c_components.py)." **In line 197 replace** "Independent high-precision … below \(10^{-30}\)." **with** "[c_normalisation.py](../precursor-review-20270102/c_normalisation.py) integrates the charge kernels at \((y,V,k)=(0.2,1,1),(0.8,1.5,2),(3,0.75,6)\) and agrees with the analytic expressions to better than \(10^{-18}\). It also sums the lattice directly with the sharp cutoff and agrees to about 0.1% at finite cutoff." **Also say** that only the last ratio line of the D416 script concerns this paper.

### 8. None of the mathematics renders on GitHub. Moderate (presentation).

The file uses `\( \)` and `\[ \]`. GitHub Markdown supports `$...$`, `$$...$$` and fenced `math` blocks. The other two manuscripts do not have this problem. Convert every `\(x\)` to `$x$`, and every display to a fenced `math` block, which protects `\,`, `\{` and `_`. In inline math write `\lbrace` rather than `\{`. My replacement texts use the file's present delimiters; convert them too.

### 9. "Twice-subtracted" is wrong (line 57). Minor.

The `s^2` moment `int ds beta^5/s` diverges logarithmically. A convergent relation needs three subtractions, and the third constant is the `s^2` counterterm. **Replace** "A twice-subtracted dispersion moment gives \(…\int_{4m^2}^\infty ds\,\beta^5/s\); differentiation" **with** "The formal \(s^2\) dispersion moment is \((\epsilon:K)/(1920\pi^2)\int_{4m^2}ds\,\beta^5/s\). It diverges logarithmically, so a convergent relation needs three subtractions, the last being the local \(s^2\) counterterm. Its mass dependence is finite; differentiation". In line 181 change "the leading twice-subtracted dispersion integral" to "the leading \(s^2\) dispersion moment".

### 10. Opaque external-selection argument (line 74). Minor.

It is correct but hard to check, and there is a two-line version. **Replace** from "To see the selection in the explicit external fixture" to "removed by the scalar comparison." **with:**

> A self-dual three-form is a symmetric bispinor \(H^{AB}\). For the fixture of section 2 these have rank one, \(H_1^{AB}\propto a^Aa^B\) and \(H_2^{AB}\propto b^Ab^B\), with \(a\wedge b\propto u\) (checked in [c_superspace.py](../precursor-review-20270102/c_superspace.py)). Each is therefore a highest-weight little-group state, the single Grassmann component \(\eta^1\eta^2\) with both indices along \(a\), or along \(b\). Each flavour of \(\delta^8(Q)\) then contributes the same \(D_{ij}\). The overall normalisation is removed by the scalar comparison.

### 11. Section 4's outstanding check is now done; say so precisely (line 109). Minor.

**Replace** the last two sentences of line 109 **with:** "The sector weights are independently reproduced without superspace by explicit Dirac, Proca and six-dimensional chiral-tensor polarisations ([c_components.py](../precursor-review-20270102/c_components.py)). Because \(v=\bar u\), the cut is a sum of \(|\langle\ell\ell'|T_{uu}|0\rangle|^2\), so each sector is non-negative, which fixes the relative signs. The numbers \(5+12+13\) at \(\beta=1\) are the standard free-field stress-tensor weights. No specialist has reviewed this."

### 12. Small items

- Line 42: the sum is over `n_1,n_2`, elsewhere `a,b`. Use one name, and say whether the zero mode is included (`I_sc` includes it; line 117 removes it).
- Line 13: the co-metric is defined in Gibbons-West (28) and its expansion needs (5)-(12). Cite those as well as 47, 50 and 59-61. The fermion coupling used in section 3 is (72).
- Line 67: HSW (11) is the index-contracted form. The explicit `lambda_+ eta_- - lambda_- eta_+` is printed below their (30). Cite both.
- Line 61: in BSvP (2.7) the symmetrised pair is the free index on gamma and the one on J, with rho contracted into the derivative. The displayed form is readable but symmetrise explicitly.
- Line 181: SWY (5.3) is written with `M_pl` and `tau_2`; `pi^2 alpha'^2/24` is the string-frame ratio after conversion. 2612.31208 (3.22) prints it directly. Cite that.
- Line 38: "explicitly excludes a vanishing external polarization normalization" means only that `eps:K` is nonzero. Say that.
- Line 199 calls for a "fresh blinded calculation" and line 3 says "Independent AI manuscript audit". Update both after this review.

**Optional addition to section 6** (it replaces the last sentence of section 1's "do not fix the absolute … coupling" with something stronger):

> In the minimal theory the absolute coefficient can also be compared. With scalar fluctuation action \(\tfrac{T_3}{2}(g-h-K_4)^{mn}\partial_m\phi\partial_n\phi\), the one-loop to classical ratio of the \(h\)–\(K_4\) cross term is \(\frac{s^2}{64\pi^2T_3}\sum(-\log m^2)\). With \(T_3=y/((2\pi)^3\alpha'^2)\), its perturbative part is \(\pi^2\alpha'^2s^2/24\), which is the relative disc correction of arXiv:2612.31208 (3.25). Its charge-\(k\) part is \(\pi\sigma_{-1}(|k|)e^{-2\pi|k|y}(\alpha's_E/2)^2\), which is \(f_1\) of Lin, Shao, Wang and Yin (3.11). This checks the state sum against known results. It does not determine a new coefficient, and we do not claim that the minimal theory controls the limit \(V\to0\).

This has had one derivation (mine) and one script. It needs a second reader before it goes in.

## Attacks that failed

- **`C_T ~ c^2` might differ between spins.** No. The kernel is unique, so one component fixes all. Explicit polarisations agree.
- **Unequal weights for the HH vertex across spins.** Scalars and fermions couple through the same `C^{mn}` and its square root `n^{mn}` (`-2k` on the Dirac operator equals `-4k` on the scalar one, in stress-tensor units). Tensors agree by the channel identity above.
- **`3 x0^2` mislabelled.** Two of the degree-two scalars are `(2,0)` and `(0,2)` in flavour degree, and the third is the little-group singlet in `(1,1)`, equal to them by SU(2)_R. Explicit tensor sums give the remaining `(r-2)^2 - 1`.
- **Threshold powers.** `beta^5`, `beta^3`, `beta` are right.
- **`2 l.l' = -s` versus `-s + 2m^2`.** Right as stated.
- **`K6 = 4K4`.** Right. With the normalised helicities of section 2 it is `2K4`, consistent with `-8uu` against `-4uu`.
- **Extra graviton vertices from `h(X)` with normal momentum.** `h`-`phi` mixing vanishes for a tangent traceless polarisation, and the `h phi HH` vertex needs a `phi` tadpole, which is zero. They do not reach the `s`-channel cut.
- **Circularity.** None found. `sigma_-1`, 30 and `1/(64 pi^2)` are derived. LSWY enters only as a comparison.

## Assumptions that remain

1. Polynomial loop numerators and a symmetric, local six-dimensional regulator for the chiral tensor (defect 1). UNRESOLVED as a theorem; standard as an assumption.
2. The leading M5 theory only. Chiral measure, M2 states and `V << l_P^2` are out of scope, as the manuscript says.
3. Novelty. A limited arXiv query on 2 January 2027 (M5-brane, one-loop, D3-brane) returned the papers already cited and nothing closer. That is not a full search. After defect 6, what is left is the explicit component and cut derivation, not the coupling.

## Use as a reference

After defects 1 to 9 are repaired, it can be cited for one thing: in the minimal M5 theory at fixed area, the opposite-helicity `HHh` two-particle cut equals the `T_uu T_vv` spectral density, with numerator `(eps:K) s^2/4` and nonzero-charge coefficient `(eps:K) sigma_-1(k) e^{-2 pi k y}/(32 pi^2)`. It cannot be cited as evidence for protection, for the next derivative, or for anything at `V -> 0`.
