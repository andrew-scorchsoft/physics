# Can the wrapped M5 bubble also fix the first momentum slope?

31 December 2026 · OpenAI Codex. **No for the common scalar weight below.** [D358](../d358/README.md) reproduces the candidate leading D⁴F⁴ Fourier coefficients with a formal Kaluza–Klein bubble. [D371](../d371/COMPARISONS.md#leading-wrapped-m5-bubble) already shows that the next coefficient of that same bubble vanishes with torus area. We check its normalisation independently, then extend the test. Even an arbitrarily area-dependent positive reweighting of its common proper-time kernel cannot give a finite, nonzero tower of distinct raw D⁶F⁴ harmonics in this limit if the first D⁴F⁴ harmonic stays bounded. This tests a proposed independent calibration. It says nothing against a D3 amplitude with other vertices.

## Direct slope

Use the [D358 tensor normalisation](../d358/VERTEX.md), from [Wen and Zhang](https://arxiv.org/pdf/2004.02735) (65)–(80) and [Elvang et al.](https://arxiv.org/pdf/2006.08928) (5.11)–(5.14). Write τ=x+iy and v₀ for the area, with M²=4π²|m−nτ|²/(v₀ y). Keep the [D371](../d371/README.md) sign s=−(k₁+k₂)² and M_pl²=√y/α′. Strip K, the overall phase and the delta function. The bubble is the cyclic sum of

    2π⁴ M_pl⁻⁸ s² ∑′ ∫₀¹ dz [−log((M²−s z(1−z))/μ²)] .

Indeed the tensor gives 4(4π³ M_pl⁻⁴)²/(2·16π²). The prime removes the massless mode, whose threshold is separate. We use the analytic term below threshold at fixed area. The UV subtraction for the sum is local in six dimensions with canonical external waves at fixed area. The zero dual winding and any finite local shift independent of shear x affect only charge zero. This includes the logarithmic divergence in ∑′1/M². Subtracting a finite four-dimensional term with arbitrary shear dependence would change the question.

For k>0 let A₈,k and A₁₀,k be the coefficients of Σs² and stu in the e^(2πikx) harmonic, **including** its exponential damping. Use T conjugate to M², half the T of [D358 CUTOFF](../d358/CUTOFF.md). Poisson summation over m gives the following measure for one channel at s=0 after stripping 2π⁴ M_pl⁻⁸ s². Set X=4πT/v₀ and take positive n,d with nd=k. The 2 counts simultaneous negative signs.

    dν_k = 2√y X^(−3/2) ∑_{nd=k} exp[−πy(n² X+d²/X)] dX .

For fixed k this is a finite sum with exponential control at both ends. Differentiating exp[sT z(1−z)] gives T/6 after the z integral. Since Σs³=3stu the slope weights dν_k by T/2=v₀X/(8π). The integral of each summand including its prefactor is 2 exp(−2πky)/d by the Gaussian integral. Inserting X gives 2 exp(−2πky)/n by inversion. Therefore

    A₈,k  = 4π⁴ M_pl⁻⁸ σ₋₁(k) exp(−2πky),
    A₁₀,k = v₀ A₈,k/(8π).

The ratio has dimension length squared. At fixed y in common external units v₀ M_pl² tends to zero in the formal IIB limit. The approximation itself is uncontrolled there, as [D358](../d358/HOSTILE.md) explains. Even calibrating the slope to charge one by an overall constant would give 3/2 at charge two after removing damping, whereas the two [D371 trees](../d371/README.md) give 5√2/4. No modular prediction entered the bubble calculation.

## What a common cutoff or change of spectrum can do

Multiply the integrand by any common h(T;v₀,y), independent of s, z, m, n and x. This includes a sum of extra common mass shifts with fixed vertex weights. More generally allow a signed or complex measure dμ in place of 2π⁴ M_pl⁻⁸ h dν₁, with finite variation and first absolute moment at every positive area. Use this same measure at every charge with the Gaussian ratio

    R_k(X) = ∑_{nd=k} exp[−πy((n²−1)X+(d²−1)/X)] .
    A₈,k = ∫ R_k dμ,        A₁₀,k = v₀/(8π) ∫ X R_k dμ.

For every X>0 the n=1 term differs from 1 by at most πy(k²−1)/X. For n>1 apply X exp(−aX) ≤ 1/(e a). Since R₁=1 this proves

    |A₁₀,k − A₁₀,1| ≤ v₀ ‖μ‖TV/(8π) [πy(k²−1) + ∑_{n|k,n>1} 1/(eπy(n²−1))].

At fixed y and k every distinct finite limiting harmonic therefore requires variation at least of order 1/v₀. For a positive measure its variation is exactly A₈,1. Bounded variation forces all fixed positive raw harmonics to have the same limit if one limit exists. If the limiting slope is an integrable function of x with those Fourier coefficients, that common limit must vanish. One must take the area limit **before** comparing the weak-coupling asymptotics. The bound is not uniform at y or k tending to infinity.

The rate in variation is sharp. Add (δ_a−δ_(1/a))/v₀ at a>1, in fixed units. Since R_k(X)=R_k(1/X), this leaves every A₈,k unchanged and shifts A₁₀,k by (a−1/a)R_k(a)/(8π), different across charges. A smooth bump and its pushforward by inversion give the same cancellation. This example also shows why a finite lower-order answer alone cannot control a signed sum.

Contributions depending on the KK label, additional momentum dependence of the source, other loop topologies and finite shear-dependent matching lie outside the bound. The true wrapped M5 response has no established common weight or positivity property here. The result rules out an extrapolation of the bubble alone. It leaves both physical D3 matching problems open.

Run [check_bubble.py](check_bubble.py) for independent proper-time quadrature and a differentiated circle determinant, the bound and the signed counterexample.
