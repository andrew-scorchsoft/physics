# D312: actual Goldstino normalization constraint and subleading sewing precedent

## Conclusion

At relative half-order the vacuum Goldstino coordinate Jacobian is restricted to one radial coefficient. A direct world-sheet evaluation is still needed: the D3/D(-1) mixed auxiliary sew is real evidence of a contact channel, not proof that its contribution survives in the full physical amplitude. An explicit smaller probe of the unknown coefficient is available.

## 1. Symmetry and collective-coordinate normalization

Let t=g_s, with mixed NS w, neutral transverse χ weighted t^(1/4), mixed/neutral retained fermions μ,λ weighted t^(3/8). In a canonical broken-Goldstino chart, an exact supersymmetry transformation δθ=h δhatθ relates the SFT fermionic coordinate θ to the actual group-orbit coordinate hatθ. The active θ has 8 components in (2_L,1_R,4) of Spin(4)×SU(4). Its endomorphism transforms in (1+3_L,1_R,1+15).

At zero source the quadratic charged-boson insertion is exclusively the singlet r=bar w w: the other W pair carries the right-handed triplet. The χ² possible singlet cannot correct the pure D(-1) disk due to translation invariance, and a D3 arc requires a charged pair. One J (right-handed triplet) likewise cannot supply a θ endomorphism; an opposite-handed field insertion would be trace-free. Fermion-pair insertions lie above half-order. A loop correction to h starts at t. Accordingly the half-order term in the vacuum h is restricted to h=1+β t r 1_8. The induced Berezin Jacobian is 1−8β t r. With the reduced n=2 moment t⟨r⟩=64π√t/5 used by D311, this contributes −512πβ√t/5 to the relative coefficient. It alters radial A only in that representation.

A coordinate chart adapted to exact broken supersymmetry can make the odd group action a translation, but the invariant measure ρ(z)d^8hatθ dz need not be flat in the transverse coordinates z. This is why moving eight charges onto external photons, valid as an external-state Ward identity, is not by itself proof that their normalized physical measure equals the leading SFT measure.

## 2. Actual primary-literature precedent

SWY, arXiv:2602.21281v1, equations (2.11), (2.12), (2.20–21), (3.6–8), use the leading collective-coordinate matching and the external chiral contour Ward identities. The footnote attached to (2.11) expressly limits the chosen fermionic coordinate relation to leading order. PCO choices matter for off-shell amplitudes.

Nathan Benjamin Agmon, *D-instantons and String Field Theory* (Harvard, 2023), chapter 2 §2.1.6, printed pp81–84, equations (2.23–31), supplies an actual higher-order SFT matching procedure, not merely a hypothesis. See https://nrs.harvard.edu/URN-3:HUL.INSTREPOS:37375763 . Agmon writes δθ=h δhatθ, with d^16θ=(det h)^(-1)d^16hatθ, and matches first-order variations of SFT effective amplitudes to true supersymmetry. The relevant relation (2.27), in the corresponding conventions, is

h_1 ∂θ W^(0) = ∂hatθ W_hat^(1) − ∂θ W^(1).

For the isolated type-IIB D(-1), the leading dilatino–Goldstino disk amplitude is −iu^α (2.64), whereas a closed scalar+dilatino+Goldstino disk includes an out-of-Siegel auxiliary exchange. In equations (2.60–62), the regulated contact and vertical terms yield −iπu^α(A_ττ+2p·k), auxiliary exchange adds +iπu^α, and their sum is −iπu^α(A_ττ−1+2p·k). The normalization contribution computed in (2.65) is nonzero (16ΔV=16π), in Agmon's own conventions. This calculation is a bulk D(-1) case, not the mixed D3/D(-1) result, but directly disproves any blanket argument that the external Ward identity protects the coordinate Jacobian.

The explicit auxiliary/dilatino/θ contact (2.182), printed p154, is −2u^α ∫_{1/(2Λ)}^{2Λ} dβ/(1+β²)→−πu^α. Thus its ratio to the leading dilatino amplitude in Agmon's same conventions is −iπ. The scalar/auxiliary contact (2.77) is +2i in the displayed orientation. Agmon's stripped κ propagator is +1/2; SWY's corresponding ξ¹ propagator is −2/C_D. Although both papers display c∂c e^(−2φ)∂ξ, their kinetic normalization/phase conventions are not identical. The raw Agmon ratio must not be imported into SWY as a real physical β. Sen, arXiv:2002.04043 §3.1–3.3, also provides explicit collective-coordinate and rigid U(1) redefinition Jacobians and the required treatment of out-of-Siegel auxiliary modes.

## 3. Exact mixed-disk sew on its W side

In SWY conventions the disk coefficient A_WWξ=−r/4 (appendix B Eq B.2, after scalar contraction), and P_ξ=−2/C_D. Therefore the product is +r/(2C_D)=t r/(2π³). No extrapolation from a leading contact term is required to know this W-side sewing factor.

Let d_ξ=A_(λ,θ,ξ)/A_(λ,θ), and s_ξ=A_(δτ,ξ)/A_(δτ) be corresponding fully normalized probe ratios in the **same** SWY fields and orientation. The relative factors of these auxiliary sews are respectively d_ξ t r/(2π³) and s_ξ t r/(2π³). In the convention of the displayed h matching identity, β_aux=(s_ξ−d_ξ)/(2π³), provided the scalar-to-dilatino external normalization is fixed at leading order. This is a precise sewing subchannel, consistent with the Gaussian auxiliary normal form (linear r source times propagator times linear probe source). It is not the complete β: off-shell vertex cells, vertical corrections, and gauge/measure terms must be joined in the same scheme.

For example, equating raw displayed vertex labels while ignoring the difference between κ and ξ would produce an imaginary probe ratio; mapping the stripped propagator via κ=iξ/2 would instead yield d_ξ=π/2 from the raw Agmon ratio. That illustrates why an unverified map cannot fix the physical sign or magnitude of the complete coefficient.

## 4. Why single mixed vertex contour residues are insufficient

The chiral broken current j=e^(−φ/2)S^αΘ_A has opposite SO(4) chirality to W=e^(−φ)ΔS^dotα. The SO(4) mixed spin product has vector exponent zero, while the ghost factor is −1/2: no simple local pole. For μ=e^(−φ/2)ΔΘ_A, the equal internal chirality spin product has leading vector exponent −1/4 and ghost exponent −1/4, again no simple pole. This forbids a naive linear current transformation mixing W and μ. Neutral physical NS W Wbar cubic couplings are excluded by Spin(4)×SU(4) (χ is an internal vector, x a world-volume vector). Likewise there is no θ_L W_R μ scalar. However the W Wbar collision in the identity channel has twist exponent −1/2, dotted-spin singlet −1/2, ghost −1: a double pole with e^(−2φ) and an auxiliary/contact channel. In fact SWY B.2 explicitly contains the nonzero ξ¹ coupling. Thus absence of ordinary local contour residues neither eliminates this contact nor proves β=0.

## 5. Minimum physical calculation to close β

Instead of a θ-photino+four-W disk, use the scalar/dilatino probe of Agmon's equation (2.27), with just one additional W Wbar pair. This is two disks:
* one closed scalar δτ with W,Wbar: one real modulus;
* one closed dilatino λ with θ,W,Wbar: two real moduli.

In either case, the total picture is −4, requiring two +1 PCO insertions. Put the boundary-changing vertices at 0 and ∞, fix the remaining real dilation by Im(z)=1 for the closed insertion, and parameterize its real part together with the θ position in the D(−1) boundary arc. Include both CP orientations as prescribed by the amplitude. Choose generic complex on-shell closed momenta with non-null parallel components so that the D3 open degeneration can be subtracted before taking the soft limit.

On the smooth complement of degeneration boundaries, the chiral-current contour gives the scalar/dilatino descendant relation. To evaluate the mismatch, the two regulated SFT contact cells, vertical PCO cells, and sewn open/closed cells must be included. The ξ¹ channel has the known W-side factor above. The gauge ghost replacement and D3-side strips have not been evaluated here. The zero-source β is determined by this mismatch, a substantially smaller target than matching the physical photon source directly.

## 6. Conditional supersymmetry closure is not yet actual

If the full gauge-quotiented action, measure, and preserved supersymmetry can all be transported to the canonical gauged hypermultiplet differential, the only possible half-order invariant residual scalar density is c_r t r+c_χ χ²; no linear auxiliary triplet is a scalar and fermion pairs enter too late. Its Q variation contains independent bar w μ+bar μ w and χλ monomials, so invariance forces both coefficients to zero. But interacting string supersymmetry closes modulo gauge and equations of motion: see Erler, arXiv:1610.03251 eqs 4.7–10. A trivial classical symmetry X=T∂S can have nonzero ordinary divergence, and its quantum BV completion affects the density. Without a proof of compatible canonical transport and BV measure, this lemma cannot eliminate β. The foregoing actual Agmon precedent and the mixed auxiliary sew make the missing calculation explicit; they do not establish the physical half-order cancellation or an all-order theorem.
