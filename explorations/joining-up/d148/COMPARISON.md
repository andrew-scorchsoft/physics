# Can the same packet be delivered with the same energy budget?

28 December 2026. This joins [D144](../d144/BOOST.md) and [D148](PROOF.md). It tests whether the incoming pair's growing energy alone explains the success of the fast receiver. See the [prior comparison](COMPARISON-SEARCH.md). The difference between mass and velocity mixing at high momentum is known.

**Kill test.** Equalise both inputs and the desired output. The fixed-test estimate in D148 would be useless if its constant grew with the boost. The vacuum bound in D144 would be useless if its intervening state had an arbitrarily high energy on the pair run. Check both explicitly.

Use two massive fields of mass one and a fixed time interval of length T covering the pulse. Put L=log(1/r), Λ=1/r, λ=C√L. Choose the fixed packet in BOOST with a sufficiently small prescribed tolerance, and boost it with exp(y)=λ. In both models take vacuum and the double occupation of this source mode as the two inputs, with signal initially in vacuum. The target is vacuum and double occupation of the corresponding freely propagated **signal** mode g at T. We only test the output in this mode before decoding. Require a fixed absolute gap in the real part of the unit displacement D(g), say at least 1/2. The target gap is (3/2) exp(−1/2) by normal ordering. Thus sufficiently accurate bare delivery achieves this test. A qubit phase change on the pair makes no difference here.

Write X₀ and X₂ for the integrals of the total original free energy on the two runs. These include the incident energy.

## A current acting through the field

In D148 the freely tracked signal displacement now varies with r. The L² spatial norm of its scalar field commutator is bounded by A ‖ν^(−1/2)g‖₂ ≤ A' λ^(−1/2), since the momentum support has frequency at least a fixed multiple of λ. This follows by Fourier transformation of the free field with its factor 1/√(2ν). Free phases have modulus one and the signal bump has uniformly bounded Fourier multiplier. Multiplication by the prescribed envelope j preserves the estimate, uniformly over the fixed interval. There is no derivative of g in the interaction-picture estimate. Each individual test is smooth.

Let Y=X₀+X₂. Equations (5) and (10) of PROOF, keeping the weight norm, require

    √λ ≤ A [ |c_r|√Y + √r (√Y+Y) ].

The pair source estimate (9) applies to each run with constants independent of g. If Y≤√(λL), then Y=O(L) for 1≤λ≤L. The second term above tends to zero, and (9) gives |c_r| ≤ A√(Y/L). Hence Y≥a√(λL). The opposite case already suffices. In particular at the chosen boost **Y≥a L^(3/4)**. If X₀ stays bounded, (9) improves this to |c_r|≤A/√L. Inserting it into the moving-test inequality in the range Y≤λL gives **X₂≥a λL** for large L. The complementary range is immediate. For the scaled sine a bounded X₀ is itself impossible.

## A current acting through momenta and gradients too

The kinetic pulse of [EXAMPLE](../d144/EXAMPLE.md) with the profiles chosen in BOOST passes the test for small fixed tolerance. BOOST estimates the joint isometry before the decoder, including the vacuum and pair columns. Its interaction strength is η/√L with η fixed. The vacuum run has X₀=O(1). Moreover the full propagator S is uniformly bounded after conjugation by W^(1/2). Indeed the diagonal propagator has this bound by EXAMPLE and the conjugated off-diagonal perturbation has norm O(η/√L) by the same rapidly decaying shift estimate. Apply variation of constants on the fixed interval. Both Bogoliubov blocks therefore send an input mode of energy O(λ) to vectors of energy O(λ), including conjugation where appropriate. For the double occupation of a mode u the excess energy over vacuum is exactly

    2 ‖w^(1/2) α u‖² + 2 ‖w^(1/2) β conjugate(u)‖²

in physical creator coordinates, since its anomalous input moment vanishes. Thus **X₂=O(λ)=O(√L)**. The time of flight and duration do not grow.

This is a separation of two specified models at corresponding nominal resolutions. One uses smooth spatial smearing, the other a sharp projection. It does not isolate the effect of changing just the interaction while holding the regulator fixed. It excludes delivery into the prescribed mode under matching energy budgets for the single-average current. It does not exclude all joint readouts of that current, establish simultaneous transfer of many packets, or price a causal final decoder. Would the separation survive a common smooth regulator?
