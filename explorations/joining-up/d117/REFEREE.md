# D117. Adversarial check of the contact obstruction

**Verdict.** The logarithmic lower bound in [CONTACT](CONTACT.md) survives the checks below, including a different input state at each cutoff. The continuum nonintegrability statement needs the weak moment equations specified there. The separate vacuum argument in [BLIND](BLIND.md) also survives, including the output cutoff and the Baire category argument. This is an independent AI review of the mathematics. It does not establish priority or provide specialist review.

## Attempts to evade the claim

I first tried two controls that preserve the vacuum when spatially uniform. For a local multiple of the free energy density the potentially dangerous cancellation is exact through the first two orders. At $k=rn$, $l=k-u$ the remaining numerator is

$$
w(k)w(l)-k\cdot l-m^2
=\tfrac12(|u|^2-(n\cdot u)^2)+O(r^{-1}).
$$

This is the **constant** term in the numerator, of order $r^0$. A local mass adjustment can remove the angular average but cannot remove the angular dependence. For an equal-mass internal rotation the residual is instead $w(k)-w(l)=n\cdot u+O(r^{-1})$. It changes sign under $n\mapsto -n$. Neither a direction-independent potential nor the even residual above cancels this on the whole sphere. A homogeneous rotation has only $u=0$ and fails the compact-support hypothesis. A spatial divergence integrates to zero and fails the nonzero-form hypothesis.

I checked the general cancellation test independently by dividing the Hamiltonian into its $pp$, $pq$ and $qq$ parts as in BLIND. For a real time test, the upper off-diagonal block of $G+G^*$ compares $\widehat A\,w_i(k)w_j(k-u)$ with a spatial polynomial of degree at most two. Unequal masses change only the direction-independent part of its constant coefficient. Parallel and transverse directions therefore force $\widehat A=0$ for each $u\ne0$, leaving a zero spatial polynomial. In the diagonal block the order-two term requires $c=d$ in BLIND's notation. The next coefficient contains $(n\cdot u)(c\cdot n)$ plus a constant. It vanishes for all $n$ only if $c=0$ and the constant vanishes. The skew part of the remaining multiplier then faces the rotation test. The two blocks are independent, so phases between them cannot help. In CONTACT's direct pair calculation, the factors $iw_i$ in each momentum slot are independent formal variables once the angular test has set all the coefficients in (3) to zero. This is why the conclusion concerns the full quadratic form, including number-preserving terms.

## Could an initial squeeze cancel the source?

With centred variables, the two differentiated slots of $\langle a_i a_j\rangle$ contribute $(BN^T)_{ij}$ and $(NB^T+B^T)_{ij}$. The last term is exactly $B$ by symmetry. An arbitrary state cannot choose its coefficient. The covariance matrix with diagonal blocks $N,1+N^T$ and upper off-diagonal block $M$ is positive by the norm square of a linear combination of creation and annihilation operators. Restrict this matrix to the high modes **before** factoring it. For $H=\{|k|\ge L\}$ this gives

$$
\|w^{1/2}M_{HH}\|_{\rm HS}^2
\le {\rm Tr}(wN_{HH})(1+\|N_{HH}\|)
\le E(1+E/L).
$$

The same estimate for $N_{HH}$ drops the $1$. Transposition or adjunction gives the other weight. In particular a macroscopically occupied low mode does not enter the large factor on the right through correlations. Only the full energy $E$ bounds the high occupation. No fourth moment or purity assumption is involved.

When testing the equations one may assume the energy integral is finite, since otherwise the target lower bound is automatic. Then the means have norm bounded by $\sqrt{E/m_*}$ almost everywhere. Against fixed Schwartz vectors the first moment equation gives locally absolutely continuous representatives, so subtracting products of means is legitimate and removes classical drives. At a sharp cutoff, use smooth tests inside the ball and extend the tested identities by the bounds on the compressed kernels. In the continuum the weak equations are a hypothesis. The calculation does not construct a dynamics for an ill-posed principal part.

For a spectator of frequency $s$, the active weight ratio in the Schur estimate is bounded by

$$
\frac{w+w'}{\sqrt{(w+s)(w'+s)}}\le
\sqrt{w/w'}+\sqrt{w'/w}.
$$

Both ratios grow at most polynomially in the momentum difference, or the sum on a creation leg. Hence the bound is uniform in $s$ and in the cutoff. From an input below $L$ to an output above $2L$ either transfer has size at least $L$. Two extra powers of decay buy $L^{-2}$. The free diagonal cannot cross this gap. All other terms use two high covariance legs. The derivative of the time test also stays in the high sector, which rules out hiding the source in rapid time oscillations.

In mass units, the shell $3\sqrt\Lambda<r<\Lambda/2$ with fixed bounded $u$ fits in the claimed two-leg output window for all sufficiently large $\Lambda$. Its integral of $dr/r$ is $\tfrac12\log\Lambda-\log 6$. One patch on which the highest surviving coefficient is nonzero suffices. Combining this source with the preceding estimates gives $\sqrt{\log\Lambda}\lesssim\sqrt X+X/\Lambda^{1/4}$. If $X<\Lambda^{1/4}$, the second term is below one. Otherwise the desired estimate already holds. The constants do not depend on the state. Removing the cutoff in this inequality alone would require a convergence argument. CONTACT avoids that step by testing the continuum equation directly.

## Which conclusions survive?

For BLIND the identity $TS^*=(SS^*-I)/2$ uses the symplectic identity with the adjoint on the right. Weak continuity bounds $S$ on compact time intervals, and the locally bounded weak derivative of each adjoint test vector gives the product rule by integration. In the output cutoff argument only the left leg of $QR$ needs the energy projection. The other leg costs $\|S\|$. The widely separated momentum blocks of $G$ have arbitrarily small Hilbert–Schmidt tails. The argument therefore needs no uniform control of the norm of a family of truncated propagators. Conversely, CONTACT's arbitrary-state estimate applies to compressed dynamics, and does not assert that same output-only estimate for arbitrary continuum inputs.

The lower semicontinuity argument uses a graph core so that the supremum of the finite sums detects an infinite weighted norm too. Baire's theorem then rules out pointwise finite vacuum energy on a whole interval with nonzero control. Dense infinite-energy times need not have full measure. Local nonintegrability follows from the independent integral estimate.

**Left open.** A different control at every cutoff need not retain a common nonzero patch or common Schur constants. The proof also leaves open probes with operator-valued linear sources, causal collection into a small memory outside the scalar contact class, and energy budgets defined using other canonical variables or subtractions.
