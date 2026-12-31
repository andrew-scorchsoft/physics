# Integration over the separation

Write g=1/τ₂, t=√g and h=χ² with χ the physical separation divided by 2π√α′. Powers below are relative to the leading charge-one exponential and prefactor at fixed string scale.

## A sufficient condition for nonpolynomial actions

Put s=max(t,h), ρ=t/s. In SWY variables take

    w=s^(-1/2)u,    μ=s^(-1/4)m,    λ=s^(3/4)l,    θ=s^(3/4)ϑ.

In the projected eight-dilatino component of [R2](R2.md) the eight leading external odd factors cancel the θ Berezin power s^(-6). The four even w coordinates contribute s^(-2), the eight mixed odd components s² and the eight lifted λ give s^(-6). Six χ integrations give a constant times h²dh. Relative to the leading power the measure is thus proportional to

    t³ h² s^(-6) dh.

Each leading canonically normalised photon contributes ρ, bounded by one. The physical insertions of w, μ carry respectively ρ s^(1/2) and ρ s^(3/4). A mixed disk including them has at least two such factors by Chan–Paton closure. These cancel the potentially dangerous ρ^(-2) of a disk. A pure disk with one closed external field also has no negative ρ power. Pure D(−1) vacuum interactions must vanish in isolated flat coordinates and pure disconnected D3 contributions must be removed.

Suppose on 0≤h≤H, H fixed and small, the residual coefficient after rescaling is P₀+s P₁+O(s²) uniformly in ρ,h/s. The P's depend on those ratios and angular variables. It suffices that the second derivative with respect to s at fixed ratios before integration is bounded by an integrable function of u after finite Berezin and external-vertex extractions, with intermediate odd powers of √s absent by symmetry. This holds for a smooth local family with polynomially bounded derivatives and a common majorant

    poly(|u|) exp[−c((h/s)|u|²+ρ²|u|⁴)], c>0.

At least one of h/s and ρ is one. The assumption permits analytic interactions of arbitrarily high valence. Only a finite number of derivatives is required. One can impose it with a local cutoff on physical w where the real part of the deformed bosonic potential obeys this lower bound. The outer region would then require its own estimate.

The integrated remainder has absolute bound proportional to

    t³ ∫₀ᴴ h² max(t,h)^(-4) dh = (4/3)t² − t³/H ,       0<t≤H.

Even a remainder O(s^(1+δ)), 0<δ<2, gives O(t^(1+δ)), enough here. At order s³ the analogous estimate is t³[1/3+log(H/t)]. In particular no intermediate-separation half-order can hide in the expansion **if this majorant holds**. The two overlap integrals from h≥H of bounded P₀ and s P₁ are O(t³) for fixed H. At h>H the mixed ground fields are gapped. At fixed finite IR cutoff and at any fixed order in the ordinary unscaled separated expansion the bare relative prefactor is t³. No negative powers occur from pure closed one-point disks or mixed fluctuations there. This does not bound the integral when the IR cutoff is taken to infinity.

## A falsification test for endpoint estimates

Multiply the above measure by the additional function

    t^(1/4) exp[−(h/t^p+t^p/h)],     0<p<1, h>0.

This contribution is invisible to every fixed positive h expansion and every fixed positive h/t expansion. The integrated power is t^(13/4−3p), by h=t^p x and dominated convergence. At p=1/2 this is t^(7/4), too small to matter. **At p=3/4 it is exactly t=√g**. The coefficient tends to ∫₀^∞ x^(-4) exp[−x−1/x]dx=2K₃(2). It is even larger in order at p=11/12. This is a failure of endpoint-only inference, not a proposed string interaction. It violates the uniform bound. Neither checking both endpoints nor knowing the isolated D311 form factors excludes nonuniformity on its own.

## Continua and topology

The [independent Ward review](WARD-REVIEW.md) gives the short list of external channels and the qualification about the unprojected coupling bound. Some checks directly inside the instanton interaction are also useful.

* With h retained, the discrete ground-state channel in the mixed two-photon disk needs the subtraction in [RF2](RF2.md). It is different from a D3 continuum. A mixed disk splitting into two mixed components connected by a D3 propagator has no separate parallel momentum conservation at either point defect. In four dimensions a single 1/p² is integrable at zero before derivative improvements. Two such edges on a tree of point vertices can have independent momenta. A four-leg D3 junction with all nodes ending on separate point disks requires four pairs of boundary changes, above the sextic vacuum window. A three-vector junction has zero abelian residue.
* A closed long tube ending at a localised source and an extended D3 has six transverse integrations. At fixed worldsheet cut its integral and position derivatives are regular at χ=0, by expanding exp(iq·χ) against a Gaussian cutoff times 1/q². Its nonanalytic dependence on external momenta is different. The radial integral of q⁵/(q²+P²) to cutoff Λ is Λ⁴/4−P²Λ²/2+P⁴ log[(Λ²+P²)/P²]/2. A p⁸ logarithm from two minimal p² brane vertices needs a charged correction to the elementary coupling, excluded in [LSWY](https://arxiv.org/pdf/1503.02077) §3.2. The isolated abelian open F⁴–D⁴F⁴ two-particle cut scales as p¹² in four dimensions.
* A scalar and photon joined to an internal open photon on a pure D3 disk have weight g from g^(-1)g(√g)². A D3 four-open disk with two external photons likewise costs g. Two bulk fermions on a sphere coupling to an instanton disk can nominally cost only g^(1/4) after the discount of 3/8 per fermion. The released θ's must still be saturated, as for the paired block of R2. These tests presume no inverse coupling power from a propagator.

This checks individual degenerations. A proof for simultaneous boundaries would have to include the projected ghost and Ramond states and the same subtraction on the higher-multiplicity comparison amplitudes. Inverse-propagator numerators can leave finite contacts. No cutoff-independent bound on the full string-field pushforward or global integration cycle control has been obtained. Run [check_uniform.py](check_uniform.py) for the overlap estimate, layer example and independent finite-volume saddle check.
