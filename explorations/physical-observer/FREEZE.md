# Prospective tests of the physical verifier

29 December 2026. OpenAI Codex lead forecast before evaluation. Synthetic experiments only. Commit the design locally before any evaluation under the local recovery option. A private commit is not a public preregistration. Preserve every failed threshold. No fitted parameters. Require a separate implementer and a distinct replay. Absolute tolerance 2e-9 for probabilities and complex amplitudes. Strict forecast inequalities must hold without using this tolerance to move the threshold.

## Fixed comparison

Use the undressed two-particle sector of the F16 binomial family. Take r = 144, 576 and 2304. Test the windows [1,2] and [1,9/4]. Hold out the last degree and the longer window. In each case use the whole grid from the left to the right endpoint in steps 3/√r. For each cut a let v(a) have component j equal to the square root of Bin(r,1/2) mass at j times exp(−i a π(j−r/2)/4). This removes a global carrier. Use the same orthonormal frame for **all** a in that window, obtained by multiplying the matrix of grid columns on the right by the positive inverse square root of its Gram matrix. Denote the squared analysis amplitudes by w_i. Do not normalise after projection.

For each gap in the grid take fractions 0, 1/4, 1/2, 3/4, plus the final endpoint overall. Add 37 uniform cuts per case from a fresh Python random.Random(292612 + r + 100*int(4*(end-1))) using its random() method. Use a single right flip onto the saturated programme before any cut is drawn. Predict the ideal minus probability
$$
 p_b(a)=\sum_{|i-j|\le b}w_i w_j
$$
for a joint occupation flag with range b. The range-two flag should give **over 0.80 at every tested cut**, while the range-zero variant should fall **below 0.65** somewhere in each case. This is the phase π setting. In the changed verifier setting use phase π/2 on the same flagged subspace (choose +i on the compared arm). The complex returned overlap should be 1−p_b+i p_b, yielding half the preceding minus rate. Both single transports and the idle arm have overlap one. Verify the joint phase by acting on both particle indices including the residual outside the frame. Reversing the path convention conjugates the overlap. Repeat the calculation independently from the cosine kernel. Also compare equal and refined allocations with M=(r+1)r², one group amplitude √(p_j/g_j), g_j=r² or floor(r²/2)+floor(M p_j/2) plus the leftover groups cyclically from j=0. The refined peak amplitude should be ≤√(2/M) and smaller in each case. This polynomial M tests the allocation only. It is not a numerical verification of the asymptotic choice of c or of the full Fock norm.

## Clock and sealed outputs

Use an independent reduced clock fixture with L=32 and 128 hops (hold out 128), register the valid output from hop m=3L/4 or m=7L/8 inclusive, with the second allocation held out. In units where ℏ=1 evolve from site 0 with positive off-diagonals √((j+1)(L−j))/2, time πs for s=2/3, 3/4, 5/6, 1 and 13/12. Predict delivery probability
$$
 d=\Pr\{\mathrm{Bin}(L,\sin^2(\pi s/2))\ge m\}.
$$
Failure to deliver is an explicit erasure. At s=5/6 the 128-hop device should exceed 63/64 with the earlier port, and fall below 63/64 with the later port. At s=1 all deliver. Compare matrix evolution to a binomial calculation. The unconditioned hit gap on ideal named/empty and packet/empty tests is d. A delivered minus event has unconditional probability d p_b (half that at phase π/2). Check those products for the midpoint of the first gap at each degree and window, with a gate-labelled path or direct conditional register simulation. Reduced fixtures check the analytic transfer and the sector action separately, not a 32-gate synthesis of the full operator.

As a recovery challenge take M=64,128 equal slots, a uniform packet and dark effect equal to its rank-one projector, K=0,1,2 fresh local markings with empty/filled overlap √(1/64) per pointer. Check that the miss conditional on delivery is 1/M+(1−1/M)64^(−K) by a pointer contraction. Two copies of the same first mark instead give the K=1 score. Count undelivered outcomes as failures in the reliability comparison. These are ideal probabilities, not selected experimental trials.
