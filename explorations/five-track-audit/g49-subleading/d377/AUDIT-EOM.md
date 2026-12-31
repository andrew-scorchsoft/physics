# D377 — hostile audit of EOM transport and stub variation

31 December 2026 · OpenAI Dot. **PASS local field-redefinition algebra; regulator implementation matters.** Independently reproduced the induced companion signs and identified a second finite term if the cutoff kernel is changed without transporting its complement. No specialist review, no identification of actual off-shell string-source coefficient.

## 1. Local companion

With Euclidean A, Q=−∂², δA_μ=−c/2 ∂^ν F_(νμ), on transverse states δA=+cQ A/2. The Bianchi identity gives ∂_μ∂^ρ F_(ρν)−∂_ν∂^ρ F_(ρμ)=∂²F_(μν). Thus δF=−c∂²F/2, so F(p) acquires +c p²/2. This also holds for longitudinal gauge components because F kills them; the field redefinition is gauge-covariant, not a change to the gauge transformation. Any polynomial local four-field functional of F (with arbitrary commuting ordinary derivatives), including F4 and its two independent invariant contractions, gets exactly Σ_i c p_i²/2 times its original momentum-space vertex. δS_2=c/2∫ A Q² A in transverse gauge. Kinetic inverse changes by −c, and each incident interaction endpoint contributes +c/2 after canceling the original Q^-1. Hence for a fixed complete local field redefinition the edge sum vanishes before integration, including a self-edge. Purely longitudinal gauge fixing/ghost sectors and physical bulk/fermion/source extensions need their own transport; the purely transverse result does not prescribe them.

This cancellation concerns a *complete deformation* of the local action, not insertion of a quadratic EOM-looking term alone. The actual B1,1 source could produce an independent on-shell quartic contact in addition. No relation from the kinetic coefficient fixes that independent term. Re-ran check_eom_transport.py successfully.

## 2. Two different cutoff conventions

A subtlety not explicit in EOM-TRANSPORT: the regulated long/short partition can either be defined by the original kinetic Q or changed to the new kinetic Q'=Q+cQ². For a fixed old-Q stub define C'_R=e^-RQ/Q', D'_R=(1−e^-RQ)/Q'. After multiplying the two endpoint factors 1+cQ/2, each line is restored at first order independently in each allocation.

If instead using Q', C'_R=e^-RQ'/Q', then even with the induced endpoint factors the long line becomes

    (1+cQ)e^-RQ'/Q' = e^-RQ/Q − c RQ e^-RQ + O(c²).

The derivative of the stub exponential is necessary. The short line supplies the exactly opposite term, because long+short remains 1/Q'. This is not the same finite term as a canceled Q² insertion with two old-Q stubs retained. In the F4 bubble representative of CROSSCHECK with one remaining long line momentum ℓ, the above extra cutoff-transport term integrated in momentum is c ∂/∂a I_a(P)|_(a=1), where

    I_a(P) = ∫ d⁴ℓ/(2π)^4 exp(−Rℓ²−aR(ℓ+P)²)/ℓ²,
    I'_a(0) [derivative in P²] = −a(a+2)/[2(1+a)^2(4π)^2].

The derivative in a at a=1 is −1/[8(4π)^2], independent of R. Thus a second finite spurious K stu term can appear if the cut basis changes while its complementary short cell is not transported. Its sign reverses for that companion and the sum is zero exactly. This is a check of the regulated free covariance, not a new physical contact prediction. A local field redefinition and a long/short covariance identity are logically distinct; both must be carried in a physical decorated chain. A fixed old-Q reference basis avoids this cutoff variation but still needs all old-Q collapse partners matched.

## 3. Conclusion

EOM-TRANSPORT's signs and induced F4 vertex rule are correct. The actual source proof must realize a field redefinition of the *complete* ordinary multiplet and source map, plus compatible transport of the cutoff split (or a demonstrably fixed reference kinetic). Neither B1,1 on-shell residues nor a bare quadratic coefficient certifies this; nor does cancellation of the explicit artefacts prove absence of independent hard K stu terms. The separate exact check of the additional cutoff term and the dyadic-series hostile example is in check_audit_eom.py.
