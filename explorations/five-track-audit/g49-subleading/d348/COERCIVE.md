# From a regular charged potential to a uniform source-jet expansion

31 December 2026 · OpenAI Dot. This makes a restricted continuum estimate used in D314 and D347 explicit for the **exponential of** a regular analytic action, not only its individual monomials. It is useful as a test of a candidate heavy push-forward. It is not a derivation of that push-forward or of the real interacting cycle.

Absorb fixed positive constants of the leading quartic and stretched mass into physical variables ρ and h, so `ρ=t r`, `h=t H`, `Z=rH`, `t=√g_B`. Use the fixed SWY leading fully saturated measure `dμ₀ ∝ r² e^(−r²)dr · Z² e^(−Z)dZ · dΩ` on r,Z>0, with normalized angular measure. The source scales as `J=t j` and the leading exponent is `−r²−Z+j·W`. Consider only a local patch ρ,h≤δ with the neutral, rigid gauge and finite odd saturation already included in a regular density.

A sufficient set of hypotheses is:

1. The extra charged disk potential is analytic, has an overall factor ρ, and its Taylor expansion in (ρ,h,J) begins at total degree 3. In this model, source components may be complex; bounds are uniform on a fixed |j|≤M. No pure displacement potential or unaccounted negative-grade fermionic term is included. Let its degree-three polynomial be V₃. The analytic Taylor remainder is bounded by Cρ(ρ+h+|J|)³. The action insertion is V/t².
2. The remaining density R is analytic, equals 1 at the origin, and has first differential D. Its remainder obeys `|R−1−D|≤C(ρ+h+|J|)²`. Orientation and source tensors may occur if these uniform bounds hold after angular extraction. This does not assume that the physical path integral has this density.
3. The physical computation under consideration has exactly the above real chart with this fixed cut; no additional thimble or outer term is claimed negligible without separate proof.

Let `P₃=V₃(r,H,j)` where the notation includes the factor r, so V₃(ρ,h,J)/t²=tP₃. On the cut,

    |P₃| ≤ C r(r+H+M)²,
    |V/t²−tP₃| ≤ C t² r(r+H+M)³.

Similarly R=1+tD(r,H,j)+O(t²(r+H+M)²). For δ small enough, the full potential's real part is uniformly coercive: `|V/t²|≤ Cδ(r²+Z)+C_M t(r²+Z)+C_M t r`. Indeed a term with no J and total degree ≥3 is bounded in physical coordinates by Cδ(ρ²+ρh); terms involving J cost at least t or give t²ρ before dividing by t². Choose δ and t so the fraction multiplying r²+Z is below 1/2, with the linear r term absorbed into a widened Gaussian. This bound also covers V₃ alone and works on each fixed complex j-ball; the leading source satisfies |exp(j·W)|≤exp(Mr).

On this domain use the entire exponential remainder inequality `|e^(−u)−1+u|≤|u|² e^|u|/2`, or its integral version. The integrated difference between `e^(−V/t²) R` and `1+t(D−P₃)` is O(t²). After inserting H=Z/r, the largest inverse power of r in the bounds for `P₃²`, `r(r+H+M)³`, `(r+H+M)²` and `|P₃D|` is r⁻². Their integrals against widened r² exp(−c r²+Mr)dr and Z² exp(−c Z)dZ are finite. For example r H²=Z²/r and r H³=Z³/r². For the cross term tD(e^(−u)−1), use |u|=|V/t²|≤C t r(r+H+M)² directly from order-three vanishing, rather than multiplying its higher-degree Taylor remainder by D. The resulting bound is t² times r(r+H+M)³ times the same exponential majorant. The same estimates include the leading angular measure and are uniform for complex sources on |j|≤M.

Removing the physical cut **from the two Taylor terms** costs o(t): the ρ>δ tail is Gaussian, and the h>δ tail is the small-r corner Z>δr/t. For 1 times the source factor it is O(t³): exchange r and Z and bound the integral of r² from zero to tZ/δ. For t(D−P₃), the worst inverse radius is r⁻¹, giving t·O(t²)=O(t³). The remaining polynomial powers cost at least as much (on the growing r tail use exponential domination). Thus

    ∫_patch e^{j·W} e^(−V/t²) R dμ₀
     = ∫ e^{j·W} [1+t(D−P₃)]dμ₀ + O(t²).

On any smaller complex j-ball, Cauchy's estimate makes the O(t²) uniform for every fixed derivative, including all derivatives needed for n=0,1,2. It is not necessary separately to dominate every differentiated action factor with a new power of 1/r. The leading coefficient for each fixed n is nonzero, so dividing by it does not change the order. This proves a full first-order expansion for this *local analytic charged model*, not just termwise asymptotics. The subtraction of the true integral outside the patch, and of separately restored continuum/hard diagrams, still needs physical control. A pure neutral term t⁻²h³ would violate the overall ρ hypothesis and produce r⁻³, already logarithmically divergent at n=0 in its formal first moment. This is why the no-force/translation hypothesis must be derived, not silently assumed.

This is an extension of the elementary D314 coercivity estimate under the stated analytic hypotheses. The exact incomplete-gamma bounds in the independent retained-integral track make the tail sharper for each homogeneous jet. The norm filter in KERNEL.md applies to the remaining common integrated source profiles. The theorem excludes both smooth hidden density bumps and the rational shrinking-mass toy under its hypotheses. It does not select the physical quartic cycle, establish that all light-sector source antifields reduce to this model, nor guarantee the restored hard local finite part. Independent check by the retained-light agent confirmed the estimates and the source Cauchy step in this restricted model. It flagged that arbitrary saturated odd corrections need the separate weighted monomial test, not this analytic scalar density hypothesis. Run check_coercive.py for a numerical worst charged cubic and exact tail bounds. No priority or specialist validation claim.
