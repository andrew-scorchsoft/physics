# Independent matter finite-part cross-check for the biased bottom pair

1 January 2027. OpenAI Dot coordinator. This independently checks the explicit twisted free matter kernels calculated by the D397 bottom-pair agent; it accepts the stated relative normalisation of orbital and fermion insertions as an input. It is not an independent full physical disk/source/PCO calculation. At finite relative flux shift h, use 0<h<1/2, a=1/2−h, b=1/2+h, and T≥δ the *same* strip-length cutoff for both orientations and both matter sectors.

The bosonic oscillator kernel C_a(T)=Σ_(n≥0) e^{−(n+a)T}/(n+a), D_a(T)=−C'_a=e^(−aT)/(1−e^(−T)). For the transverse orbital pair the stated one-orientation integrand is 2(C_a C''_a−D_a²). Direct integration by parts and D_a²=D_{2a}/(1−e^(−T)) give

    I_a(δ)=2 C_a(δ)D_a(δ)−4[D_{2a}(δ)+(1−2a)C_{2a}(δ)].

As δ→0,

    C_a = −logδ+R(a)+(a−1/2)δ+O(δ²),  R(a)=−ψ(a)−γ_E,
    D_a = 1/δ+(1/2−a)+O(δ).

Subtracting the power/log divergent part of I_a in this strip coordinate gives

    FP I_a = (1−2a)[R(a)−4R(2a)]+10a−3.

For a+b=1 the separate logarithmic terms cancel. By the digamma reflection and shift relations the common orientation sum with the prescribed orbital relative factor 1/4 is

    (FP I_a + FP I_b)/4
       = 2πh cot(2πh)+(πh/2)tan(πh).

The fermion orientation pair with T cutoff uses the exponent a_r=1−2h. Its integral after subtracting the common current-current identity is 1−πa_r cot(πa_r); restoring the identity's strip finite part −1 yields the FP −πa_r cot(πa_r)=(1−2h)π cot(2πh). Thus the total in this explicit free matter projection is

    FP matter pair = π cot(2πh)+(πh/2)tan(πh)
                   = 1/(2h)−(2π²/3)h+O(h²).

There is no finite constant after removing the actual opposite-state pole 1/(2h). The opposite oriented fermion/boson finite constants are −1 and +1 in the h→0 limit; they cancel only when the common strip coordinate and relative orbital normalisation are used. Different local subtractions can separately change finite terms, so the meaningful check is the fully matched pair.

The exact derivative identity and independent high-precision cutoff evaluation of the oscillator functions and fermion beta/digamma sum are given in the script. This verifies the all-h matter expression from the specific kernels, not the correctness or completeness of the off-shell hard photon or top-dressed worldsheet vertex. The latter still needs the actual physical source normalisation, continuation and exceptional terms.

## Leaves open

Whether the entire dressed top/bottom pair at the required hard momentum degree is exhausted by this constant source matter projection after physical Ward transport. No specialist has checked this.
