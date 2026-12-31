# Exact mixed source-only annulus oscillator expansion

This separate order calculation assumes the ordinary two-angle free-string annulus with both orientations, source-only (no W insertion) at χ=0, and the exact retained-light subtraction in the same open-channel heat prescription. It does not compute the full finite physical instanton amplitude or the W² annulus/ghost contribution at half order. The angled-brane annulus character is standard (e.g. [hep-th/9801135](https://arxiv.org/abs/hep-th/9801135) Eq.4; [Seiberg–Witten hep-th/9908142](https://arxiv.org/abs/hep-th/9908142) §5).

For modulus ℓ>0, τ=iℓ, z_i=iℓν_i, a GSO-summed mixed oscillator character per orientation is proportional to

    [θ3(0)^2 θ3(z1)θ3(z2)−θ4(0)^2 θ4(z1)θ4(z2)−θ2(0)^2 θ2(z1)θ2(z2)] / [2η^6 θ1(z1)θ1(z2)].

Here theta functions use period 1 in z. With active angle difference 2J=ν1−ν2 and fixed average 1/2, z=(z1+z2)/2=τ/2 and d=(z1−z2)/2=iℓJ, Riemann addition identity gives the equivalent expression (signed to reproduce light-state trace)

    Z(J,ℓ) = − θ1(z)^2 θ1(d)^2/[η^6 θ1(z+d)θ1(z−d)].

The sign fixes Z=4π²ℓ²J²+… matching exact retained light trace 2cosh(2πℓJ)−2. In fact the J² coefficient is independent of the nonzero inactive average as long as denominator nonzero; θ1'(0)=2πη³. With canonical fixed average τ/2, use θ1'''/θ1' at zero =−π² E2 and ∂²logθ1(z)|_(τ/2)=−π²/3(E2−θ2(0)^4−θ3(0)^4). This gives

    Z=4π²ℓ²J² + (4π⁴ℓ⁴/3)(θ2^4+θ3^4) J⁴ + O(J⁶).

Subtracting the exact light trace, the quadratic contribution of every massive oscillator cancels in the sum **pointwise in ℓ**. The first massive J⁴ coefficient is (4π⁴ℓ⁴/3)(θ2^4+θ3^4−1). With both orientations and ordinary dℓ/ℓ measure (its quadratic light integral reproduces J²/h² from SWY displaced boson determinant), the corresponding zero-separation massive source-only integral is

    C_massive = (4π⁴/3) ∫₀∞ dℓ ℓ³(θ2(0|iℓ)^4+θ3(0|iℓ)^4−1)
              = 28π⁴ ζ(3)/15.

Proof: Jacobi four-square identity gives θ2⁴+θ3⁴−1=24 Σ_(n≥1) σ1(oddpart n) exp(−πnℓ). The terms are positive. Integrate them, ∫ℓ³ exp(−πnℓ)dℓ=6/(πn)^4, and sum the Dirichlet series ζ(4)(1−2^-3)ζ(3). Thus the Mellin integral is 7ζ(3)/5. It converges at large ℓ exponentially and at small ℓ because modular transformation gives O(ℓ^-2), total O(ℓ). At scaled source j=J/sqrt(a), a=t/(16π³), this is 7 ζ(3)/(960π²) t² j⁴. It is positive and nonzero, disproving any inference that *every source-only oscillator contribution* cancels at all powers. It is a restricted annulus contact, not a nonzero complete scattering correction. In particular it starts at t² after rescaling, not the half-order target. A mass-dependent separation regulator multiplies the integrand and changes finite coefficient before the stated χ=0 limit. Other source contact, worldsheet topologies and retained modes need consistent matching.

`check_annulus_massive.py` tests the character expansion with mpmath at five moduli and computes the Mellin coefficient independently using modular transformation. Both matched; no specialist validation.

### Finite separation and normalization check

For h=χ²≥0 the massive J⁴ coefficient with separation factor exp(−2πℓ h) is exactly

    C4(h)=192 Σ_(n≥1) σ1(oddpart n)/(n+2h)^4.

It converges absolutely, is analytic near h=0, and C4'(0)=−16π⁴ζ(5), derived by differentiating and using Dirichlet series at s=5. The annulus measure and sign are independently fixed by the light integral (for h>|J|): ∫₀∞ (dℓ/ℓ) e^(−2πℓh)[2cosh(2πℓJ)−2]=log[h²/(h²−J²)], exactly the retained mixed boson determinant ratio. The two orientations times dℓ/(2ℓ) give the chosen measure. Dividing the scaled j⁴ contact by the leading Gaussian j⁴/32 coefficient gives +7ζ(3)t²/(30π²), about 0.02841856 t², for this one constant-background source-only sector under matched source conventions. This is not the total physical order-t² scattering coefficient. T-dual oscillator derivation and direct numerical Fock checks (separate implementation) corroborate the character. The full oscillator tower is not automatically canceled just by an index argument with eight broken Goldstinos: a long multiplet retains four complex zero-mode Clifford pairs whose signed trace in a generic spin-source J is a product of four sinh factors, so it can first survive at J⁴. This is a logical restriction, not proof the physical photon source equals that spin trace.

## Exact all-power recurrence and further evaluated coefficients

Use the theta/Weierstrass addition identity to write the character as

    Z(J,ℓ)=−4π²/[℘(iℓJ|τ)−e3], τ=iℓ, e3=℘(τ/2)=−π²(θ2⁴+θ3⁴)/3.

Expanding the Weierstrass function at zero gives the next source powers. With A=θ2⁴+θ3⁴, A²=(E4(τ/2)+4E4(τ))/5 and the standard ℘ expansion, elementary modular identities give

    Z6 = (4π⁶ℓ⁶/45)[E4(τ/2)+E4(τ)],
    Z8 = (4π⁸ℓ⁸/315)[2E6(τ)−E6(τ/2)].

After removing the exact light coefficients (bracket constants 2 and 1 respectively), the same convergent Mellin integration evaluates

    C6(0)=2600 ζ(6)ζ(3),
    C8(0)=32004 ζ(8)ζ(3).

The integrals use the divisor-sum expansions of E4 and E6 and weights 1+2^-6, 1−2·2^-8 respectively. Independently verified via direct character expansion, modular transformation and numerical integration in `check_annulus_massive.py`.

More strongly, using ℘−e3=(π²θ3⁴)/sn²(πθ3²d,k), k²=θ2⁴/θ3⁴, and the standard Fourier expansion of sn² (periods 2K,2iK'), put q=e^(−πℓ) and d=iℓJ. In the strip |Re J|<1/2,

    Z=32/(θ2⁴θ3⁴) Σ_(n≥1) n q^n/(1−q^(2n)) [cosh(2πnℓJ)−1].

In particular Σ n³ q^n/(1−q^(2n))=θ2⁴θ3⁴/16 (equivalently the weight-four Eisenstein difference). Thus with positive weights

    w_n = n³ q^n/(1−q^(2n)) / Σ_k k³ q^k/(1−q^(2k)), Σ w_n=1,
    Z=2Σ w_n/n² [cosh(2πnℓJ)−1].

The even coefficient at J^(2m) is the light coefficient 2(2πℓ)^(2m)/(2m)! times Σ w_n n^(2m−2). Hence the quadratic coefficient exactly equals light, and **all higher even coefficients have a strictly positive massive remainder** at every ℓ>0. Coefficient formula can also be written from

    Σ n^(2m+1) q^n/(1−q^(2n)) = −B_(2m+2)/(4m+4)[E_(2m+2)(τ/2)−E_(2m+2)(τ)]

with conventional Bernoulli numbers. This is an all-power result for the ground-excised source-only true oscillator character in the stated canonical fixed-average angle scheme, not a protection theorem for the physical four-photon amplitude. The integrated ground-subtracted character converges locally for |Re J|<1/4, since at large ℓ n=2 terms scale at worst e^(−πℓ+4πℓ|Re J|) and n=1 correction has O(q), and the small-ℓ modular expression is O(ℓ²) for J locally near zero. χ separation factor further damps the integral. All Taylor coefficients can be integrated termwise on compact subsets within that domain if the same ground subtraction and angle conventions hold. In particular the higher-order constant-source sector does not vanish universally even if the first physical half-order amplitude eventually cancels. There is no claim that any of the above is a full physical on-shell D4F4 coefficient.

At source power J¹⁰ a genuinely new mathematical feature appears: cusp forms enter. Write v=π²ℓ²J², Z=4vΣ a_m v^m. From Weierstrass expansion, with B=θ2⁴θ3⁴,

    a4=2 E4²/14175+17 E4 B/945+5 B²/63
       =−58 E8(τ)/240975+92 E8(τ/2)/240975+16 f8/153,
    f8=η(τ)^8η(τ/2)^8 = B(E4−B)/16.

The light constant is 2/14175. The same Mellin integration therefore gives

    C10(0)=(4519200/17) ζ(10)ζ(3)+(2580480/17)L(f8,10),

where L uses Fourier variable e^{πiτ} and leading coefficient 1. Direct mpmath quadrature gives C10≈470511.04834696 and L≈0.992431407842249. Hence the lower pure ζ products are not generic. The all-source positivity proof bypasses the sign of each individual modular Fourier coefficient. For recurrence, a₀=1 and a_m=(A/3)a_(m−1)−Σ_(k=2)^m (−1)^k(2k−1)2ζ(2k)π^(−2k) E_(2k) a_(m−k), A=θ2⁴+θ3⁴. Each weight 2m holomorphic modular form generates the integrated, light-excised Mellin coefficients. This is a restricted exact oscillator calculation, not an all-order physical D3 scattering theory.

**Exact massive threshold and asymptotic coefficient growth.** The first excited weighted term has w₂=8q+O(q²) as ℓ→∞. In the massive (light-subtracted) character its leading contribution is 4q[cosh(4πℓJ)−1]−16q[cosh(2πℓJ)−1]. The former integrates over dℓ/ℓ to −2log(1−16J²); the latter and the finite interval adjustment are analytic in a larger strip. The remainder from w₂−8q and n≥3 is exponentially bounded for |Re J|<1/3 (next threshold n=3). Therefore at zero separation the massive source integral is exactly

    M(J) = −2 log(1−16J²) + analytic remainder on |Re J|<1/3.

Its Taylor radius is precisely 1/4 and as m→∞ its J^(2m) coefficient is 2·16^m/m plus exponentially smaller coefficients from the analytic remainder. This nearest threshold is for the ground-excised source-only open-channel annulus, not the radius of the full instanton amplitude or the weak-coupling expansion. At h>0 the first gap shifts; local integrated convergence holds for |Re J|<min(1/2,1/4+h/2). The positivity and logarithmic threshold give an all-power concrete benchmark that any matched source-only oscillator calculation must reproduce.
