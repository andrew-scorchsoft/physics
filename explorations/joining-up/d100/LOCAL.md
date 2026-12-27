# D100. A qubit in a packet made with a compact field smear

**PROVED for this family.** In d=1,2,3 spatial dimensions fix a free scalar mass m>0 and a real nonnegative, nonzero, smooth compactly supported g. Write ω=√(m²−Δ) and normalise f=ω^(−1/2)g to unit norm by scaling g. This is the one-particle vector of a local field smear. Use its **same-mode pair** and vacuum as an unknown qubit, including an arbitrary untouched reference. Let ε be worst-case output trace distance (half norm) from ideal transfer to the probe qubit. At fixed sufficiently large mean energy allowance per gate the optimum algebraic radius R satisfies

    ¼ ≤ liminf mR/ln(1/ε) ≤ limsup mR/ln(1/ε) ≤ ½.                  (1)

This is an order result. The constants do not match. The lower bound needs only that the device and its dilation commute with the exterior on the time-zero slice. For the upper bound allow local mode operations in the diamond |x|+|t|<R, with the gate convention of [BLIND](BLIND.md). The [causal pulse](CAUSAL.md) instead delivers the logical information to a subsystem of a distributed probe field. Its energy convention and dimension restrictions matter.

## An exterior measurement bounds any recovery

Set h=ω^(−1)g. At large distance r it obeys uniformly in direction

    c r^(−d/2) exp(−mr) ≤ h(x) ≤ C r^(−d/2) exp(−mr),     |∇h(x)| ≤ C r^(−d/2) exp(−mr).

Indeed, in the heat representation in BLIND set the integration variable to r exp(v)/(2m) in the kernel of ω^(−1). Apart from constants the result is r^((1−d)/2) times the integral over the line of exp[(1−d)v/2−mr cosh v]. The integral is comparable to exp(−mr)/√r by cosh v≥1+v²/2 and restriction to |v|≤1/√(mr) for the lower bound. Differentiating gives the same upper order since the extra cosh v is integrable against the Gaussian bound. Convolution with fixed nonnegative g retains both bounds.

Take g' a fixed translated copy of g just beyond R with a constant gap, and f'=ω^(−1/2)g'. Then c_R=⟨f',f⟩ is at least a constant times R^(−d/2) exp(−mR). For the exterior unitary W=exp(i φ(g')) the vacuum-to-pair matrix element has magnitude exp(−1/4)c_R²/(2√2) by normal ordering, with φ as in BLIND. This is an observable of the discarded field, not a particle projection on an assumed spatial tensor factor.

Let the dilated outputs on the basis states be Ψ₀, Ψ₁. Their components on the wrong probe value have norm at most √ε by a probe measurement. Since W commutes with the operation and acts outside the probe, its matrix element between these vectors is unchanged. Resolving the probe identity gives an upper bound 2√ε on that magnitude. Thus ε≥c R^(−2d) exp(−4mR). This proves the lower half of (1), even without an energy bound. The exterior witness and information leakage principles are known, see [SEARCH](SEARCH.md).

## Smooth truncation with a quadratic channel error

Choose χ equal to one inside R−2/m and zero beyond R−1/m, with a fixed smooth transition. Take R large enough to contain supp g on the plateau. Use the local canonical pair Q=φ(g) and P=π(χh). It has [Q,P]=i since ∫ g χh=1. In real one-particle notation these are exactly

    Q=Q_f,      P=P_f + δ P_u,
    δu=ω^(1/2)(χ−1)h,      ‖u‖=1,      u ⟂ f.

The orthogonality follows from disjoint support of g and (χ−1)h. The tail estimates and the smooth transition give

    δ≤m^(−1/2) ‖ω(χ−1)h‖ ≤ C R^(−1/2) exp(−mR).

Here the squared norm of ω applied to the tail is its mass-weighted Sobolev norm squared. The physical vacuum occupancy of the new oscillator is δ²/4. Its two one-particle coefficients have bounded energy norms uniformly in R. A sharp spatial crop need not share that property.

The restriction of the input to this oscillator is exactly a mixture of momentum translations of the ideal f mode. This follows by testing every Weyl operator of Q,P. The u mode is in vacuum and commutes with f, so δP_u contributes independent real Gaussian noise of variance δ²/2. This is an identity of reduced states. It requires no access to u. The trace distance on the code, with reference, is O(δ²). Indeed expand conjugation by exp(i x Q_f) through first order with integral remainder in trace norm. The linear term averages to zero. The second derivative has norm bounded by 2‖Q_f² ψ‖+2‖Q_f ψ‖² on a purified input ψ, uniformly finite on levels 0 and 2. Unitary invariance keeps this bound along the full orbit.

Transfer levels 0,2 of the actual mode to the qubit by the gate in BLIND, or simply exchange |2,0⟩ with |0,1⟩. Either choice is exact on the unperturbed code. Contractivity gives ε≤C R^(−1) exp(−2mR), proving the upper half of (1). The bounded commutator energy estimate in BLIND applies throughout this abstract gate since the coefficient norms just estimated are uniform. The smearing and the time-zero oscillator are in the continuum. Projecting onto a finite momentum band before defining locality changes the problem.

## What a causal field probe receives

One can define a qubit directly **inside** the probe mode, with levels 0 and 2 mapped onto |0,e₀⟩ and |1,e₀⟩, and 1 onto |1,e₁⟩. Complete this to a basis permutation using all remaining levels. Restriction to the qubit matrix algebra is an exact decoder on levels 0 and 2. On levels 0 through 2 its reduced output coincides with the two-exchange decoder in BLIND since the auxiliary labels on one and zero survivors differ. For higher levels no such agreement is required. In BLIND the norm of the component outside levels 0 through 2 is O(δ_R) by its spectral estimate, so this replacement preserves that asymptotic too.

Apply CAUSAL with any fixed pulse fraction ξ>0 (called δ there). It transfers this entire observable algebra, including reference correlations, within footprint (1+3ξ)R. For d≤2 the pulse bound holds throughout. For d=3 it holds at the endpoints only. Taking first the small-error limit then ξ down to zero gives the same radius bounds (1) for transfer to such a probe subsystem under those respective budgets. Likewise for the stretched packet of BLIND in d=3, under the endpoint budget the least causal footprint radius has leading equivalent ln³(1/ε)/(8m). This last squeeze concerns radius only. It gives no sharp error at a fixed footprint. The restricted probe is still distributed. A single physical memory at the tip of the diamond would require a further collection protocol.

## What remains open

Can one close the factor of two in (1), or attain these scales with a causal coupling keeping the free energy bounded at every time in three dimensions? The compact packet and the slow tail of BLIND are different normalised states of the same mass. Smoothness alone cannot specify one law for the required radius.
