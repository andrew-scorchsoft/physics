# Actual nonlinear M5 scalar cut

D412's free-tensor Hessian did not contain the H field. We now exhibit an actual nonzero nonlinear mixed scalar-loop contribution and calculate its six-derivative Fourier dependence. This is not the full chiral tensor multiplet or UV theory.

[Gibbons–West hep-th/0011149](https://arxiv.org/abs/hep-th/0011149) (44–50),(59–61): transverse scalar kinetics use the Boillat co-metric C=g−4h_aux²+O(h_aux⁴). In GW conventions H_GW=h_aux+⋯; in rescaled H=4H_GW conventions (e.g. [1001.0906](https://arxiv.org/abs/1001.0906) (8–14)) this is δC_mn=−H_mab H_n{}^ab/4. Retain convention-dependent overall coupling separately.

Take mostly plus six-dimensional metric, ε012345=+1, Hodge with first output indices. p1=e0+e1,p2=e0−e1,u=e2+i e3,F_i=p_i∧u. H1=F1∧(e4−i e5)/√2, H2=F2∧(e4+i e5)/√2. Both are self-dual in this convention (the reverse torus assignments are anti-self-dual). Their cross term K_mn=H1_mab H2_n{}^ab+H2_mab H1_n{}^ab=−8u_m u_n, purely tangent TT. Tangent graviton ε=(e2−i e3)^⊗2, 11D null k=−p1−p2+2e6, gives ε:K=−32. The scalar H²φ² and hφ² couplings are nonzero.

Stripping the common coupling, signs of the analytic continuation, five scalar multiplicity and loop symmetry, the scalar two-propagator integral is

$$I=\sum_{KK}\int\frac{d^4l}{(2\pi)^4}\frac{(\epsilon^{ab}l_a l_b)(K^{cd}l_c l_d)}{(l^2+r^2)((l+P)^2+r^2)}.$$

P=p1+p2 is annihilated by both tensors, so the Feynman shift is exact. The Gaussian fourth moment gives I=(ε:K)/(32π²)∫_0^1 dx ∫_0^∞ dt t^-3 exp(−t[r²+x(1−x)P²]). The coefficient of (P²)² is (ε:K)/(1920π²)∫dt/t Σexp(−tr²) because ∫x²(1−x)²dx/2=1/60. The finite nonzero Fourier charge of this expression is (ε:K)/(960π²) σ_-1(k) exp(−2π|k|y), with phase exp(2πikx), exactly no algebraic fluctuations. This particular scalar loop is a real test of the nonlinear H insertion, without assuming its full normalisation.

Independent cut check: write s=−P²>4r², β=√(1−4r²/s), spatial loop momentum Q²=sβ²/4. Angular average (ε ll)(K ll)=2 ε:K Q⁴/15; two-body phase space β/(8π) gives cut (ε:K)Q⁴β/(60π). Schwinger continuation t^-3 gives −Δ²log Δ/2; Im I(s)=(ε:K)s²β⁵/(1920π) equals half that cut. The twice-subtracted dispersion coefficient is (ε:K)/(1920π²)∫_{4r²}∞ ds β⁵/s; differentiating in r² gives −(ε:K)/(1920π²r²), agreeing with the proper-time integral. UV constant independent of shape does not affect nonzero charges.

## Wider multiplet cut class

[Heydeman–Schwarz–Wen arXiv:1710.02170](https://arxiv.org/abs/1710.02170) §3.1 (30–34) gives the leading local four-point δ⁸Q amplitude. A tangent TT graviton uses the free stress tensor. Physical intermediate state sums have polynomial numerators: scalar constant, fermion slashed l, chiral H^{AB}=λ^A_a λ^B_b ζ^{ab} with spin-one sum ε^{a(c}ε^{d)b}, giving a polynomial proportional to (l^{AC}l^{BD}+l^{AD}l^{BC})/2. This avoids PST axial denominators on the cut. Neutral H pair and zero external KK permit only r² contractions in torus plane. A polynomial lift of the physical two-propagator cut then falls into D412's half-integer Bessel class. This proves absence of relative half-powers for this cut-constructible class, not the full quantum effective action.

At first nonlinear order canonical H yields 1/(T5 V); the local six-derivative integral must be dimensionless. Any polynomial inverse-propagator ambiguity becomes a tadpole with positive loop mass dimension or a contact; it needs an additional inverse scale to contribute at this derivative order. The leading local hH²φ² seagull has at most four external derivatives including pullback terms. Field redefinitions and external residue effects must still be matched. GW (64–74) illustrates why a common characteristic cone is insufficient to infer a full fermionic or chiral-tensor determinant. The actual full supersummed numerator and all cut-free terms, nonlocal chiral measure and UV matching at shrinking torus including massive M2 sectors are not shown. Don't use the scalar contribution as the coefficient of the entire multiplet.

**Decision:** an actual nonlinear scalar loop and a broader restricted physical-cut argument independently support the absence of half-order within the low-energy class. Neither settles ρ1 or c_half.
