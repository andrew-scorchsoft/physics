# D418 · The remaining D417 mixed scalar stub logarithm

This is the literal local cyclic scalar partner in D417 (PR #239), not the complete physical mixed bulk-photon amplitude. D311 FERMION second wave supplies the kinetic-aware retained stub shift; D345 and [Green–Gutperle hep-th/0002011v2](https://arxiv.org/pdf/hep-th/0002011v2) (4.10),(4.22–28) supply relative χ−Φ, λ−Φ for the background scalar superfield. Original [SWY 2602.21281v1](https://arxiv.org/html/2602.21281v1) (2.16),(2.26),(A.5),(A.44) normalize mixed W/R kinetic and spin numerators.

Use S=χ·e, A_e=eΣ, B=χbarΣ, T=barΣ(e)Σ(χ), U=B A_e, T+U=2SI. Let c=2δL, L=logα, Ekin=−h r+2i b^T Aχ m and E_mix=i(Lw^T b+Lbar^T m). At fixed χ the scalar mark is E_e=2S r−2i b^T A_e m. Base kinetic-aware shift V0 uses W block δw=(c/2)∂barw E_int (and conjugate), R δb=(c/4)B Lbar, δm=(c/4)B Lw. Acting on E_e gives in mixing sector
$$V_0 E_e|_{mix}=(ic/2)(Lw^T(2SI+U)b+Lbar^T(2SI+U)m)=iδL (Lw^T(4SI-T)b+Lbar^T(4SI-T)m).$$
Both independent exterior algebra implementations reproduce the ordered signs and tensor identities exactly; B^T=−B, reorder odd bilinears before contracting.

**Crucial hostile correction: this is only half of the actual labelled rim.** The canonical scalar complex-W cubic is 2Sr, Yukawa iLw b or iLbar m, W covariance 1/h; distinct labelled scalar+Yukawa sewing yields 2iS/h, no 1/2. Ordered D417 κ=2i relative to dimensionless scalar shift normalization and common CP convention. Ramond cubic/picture gives iU/h consistent with this normalization. Hence actual log derivative is 2i δL(4SI−T), not i δL. Rescaling the scalar cannot eliminate this factor two because it rescales both numerator and mark. The base-vector-only inference would be false.

## Actual source-dependent field change supplies the other half

For **external scalar insertion at fixed χ**, E_int(ε)=E_int+ε E_e. The same kinetic-aware construction V(ε)=½ δP ∂ E_int(ε)=V0+ε Ve has
$$δw_e=cS w,\quad δ\bar w_e=cS\bar w,\quad δb_e=(c/2)U b,\quad δm_e=(c/2)U m.$$
Direct left Grassmann signs give Ve E_mix=V0 E_e|mix exactly, total V0 E_e+Ve E_int covers the complete factor 2 in actual rim. Ve(−ar²) and Ve z equal corresponding W-Euler parts of V0 E_e (−4ca S r² and 2c S z). The scalar-specific kinetic attenuation is
$$V_e E_{kin}=-ch E_e,$$
using U^T Aχ+Aχ U=2h A_e. This matches two-mixed-leg external cubic factor e^-2Lh. Divergence vanishes: bosonic four real W gives 4cS, eight mixed Grassmann gives −c tr U=−4cS. There is no extra scalar-dependent Jacobian from this source shift. At fixed χ, ordinary polynomial W shifts and Gaussian/quartic damping at infinity (a>0) together with exact Berezin integration yield
$$\int \mathrm{div}\{(V_0+ε V_e)e^{E+εE_e}P\}=0$$
for any polynomial spectator P with appropriate source transport. Expanding ε includes **both** cross halves, scalar kinetic attenuation, Ve divergence and transported P. The fixed-χ identity can then be integrated in χ; no uniform claim outside this polynomial retained sector. This establishes the entire D417 local logarithm lives in the common source-dependent retained coordinate direction, *provided the actual full effective vertices and probe map use it*. It does not mean the bare log cancels if only one term is removed.

Distinguish a **moving background** χ→χ−εe: E_e is then a kinetic derivative, not a separate interaction, and ∂_eP_R shift via B→B−ε barΣ(e) contributes a further T term on kinetic, giving total background variation matching ∂_Φ(−c h E_mix)=2c S E_mix. Do not include this moving-background term *as well as* Ve of the external-mark prescription; that would double count. The fixed-mark vs derivative-of-background distinction is genuine.

Primary Green–Gutperle (4.22–24) relative scalar Φ_AB contains θ²F^−, θ³ derivative photino, θ⁴ derivative scalar, whereas photon field-strength source has θ⁴ derivative²F^−. Thus this isolated scalar-mark monomial alone, promoted using only the leading scalar superfield, gives θ² and with another top photon θ⁴ totals θ⁶, insufficient for mixed bottom-bulk/two-top-photon θ⁸ saturation. Extra θ-dependent source or measure matching is precisely the distinct physical issue. The fixed-χ superdivergence can be applied formally coefficientwise in θ with common relative sources; do not infer that the actual finite-momentum physical θ-dressed photon source equals that common map. The local scalar mark at p_parallel=0 is not LSWY's nonsoft D²RF² vertex.

**Decision:** the factor-two mismatch is resolved by a necessary source-dependent vector, verified independently in both descriptions and by canonical ordered residues. This completes local retained scalar logarithm identification, not the full physical mixed half-order. Full quantum source/BV transport, other topologies, exceptional states, and finite nonsoft physical coefficient remain. No specialist review.
