# D117. Adversarial check of rapid controls

**Verdict.** [RAPID](RAPID.md) survives for the stated homogeneous quadratic Hamiltonians. I tried to retain a nonzero averaged interaction, generate a finite effect through noncommuting excursions near the cutoff, and read a fixed code through a moving probe observable. The last test matters because convergence of individual probe expectations would leave the readout question open. This is an independent AI check of the argument, without specialist review or a priority assessment.

## Can a cancellation drift with the cutoff?

I used the real covariance from [BLIND](BLIND.md) to cross-check the pair equation. For the all-vacuum test the uniform energy bound controls the Hilbert–Schmidt norm of the antilinear part by the mass gap. The symplectic identity then bounds the norm of the whole evolution by
$C=\sqrt{1+E/m_*}+\sqrt{E/m_*}$, where $E$ is the common energy ceiling. Hence $R=(SS^*-1)/2$ has $\|W^{1/2}R\|_{\rm HS}\le C\sqrt{2E}$ in real coordinates. The free part cancels in $G+G^*$. Testing the covariance equation against a fixed smooth time function gives a uniform minus norm for the tested symmetric perturbation, since $W^{-1/2}GW^{-1/2}$ is uniformly bounded. Spatial compression commutes with the weights. No time derivative of a coefficient enters.

On bounded momentum sets the tested kernels converge along the weak-star subsequence because all spatial supports lie in a common compact set. Exhausting these sets gives a finite minus norm for the limit. The angular test of BLIND now applies to the **limit**. In particular, the direction-dependent constant term $-(n\cdot u)^2/2$ in the frequency product cannot be absorbed by a spatial polynomial, and a skew rotation leaves the odd factor $n\cdot u$. Compact support excludes a kernel concentrated at $u=0$. This route agrees with [CONTACT](CONTACT.md) and does not assume a common divergent momentum patch for the varying controls.

## Can high modes feed the signal back?

Here is a separate check of the primitive estimate. Put the spatial operators $A,K,L$ of BLIND in differential form with all derivatives acting to the right, collecting equal multi-indices before taking limits. Each resulting coefficient $a_\Lambda$ has uniformly bounded spatial derivatives of all orders. Its weak-star limit is zero because the limiting tested differential operator is zero. One can identify its coefficients by applying it to localised plane waves and comparing the powers of the wave vector.

The functions $\int_0^t a_\Lambda(s,x)\,ds$ and all their spatial derivatives are equicontinuous in space and Lipschitz in time, uniformly at each fixed derivative order. They converge uniformly to zero by compactness and the weak limit, using interval indicators as time tests. Write $P_\Lambda(t)=\int_0^t V_\Lambda(s)\,ds$ for the compressed generator primitive. The Sobolev count in BLIND gives
$$
\sup_t\|P_\Lambda(t)^*\|_{H^{s+1}\to H^s}=o(1),\qquad s=0,1 .
$$
Indeed, multiplication on the finitely many required Sobolev spaces costs only finitely many coefficient derivatives, and the sharp projection has norm at most one on each space. This avoids any claim of spatial localisation after a sharp projection.

Integrate the derivative of $S_\Lambda(t)^*P_\Lambda(t)^*g(t)$ with $g(t)=U(T-t)^*f$. Besides the desired Duhamel integrand there are two terms,
$$
S_\Lambda^*G_\Lambda^*P_\Lambda^*g,
\qquad S_\Lambda^*P_\Lambda^*\dot g .
$$
The first tends uniformly to zero since $G_\Lambda^*:H^1\to L^2$ is uniformly bounded. The second uses $\dot g\in H^1$ for smooth $f$. The endpoint term also vanishes. This checks the order of factors in RAPID without requiring any regularity of the evolving state at high momentum. A growing norm of the generator on the full cutoff space therefore does not rescue a fixed test.

## Can a moving readout amplify a small effect?

For any sequence of probe contractions, the pulled-back operators admit a weak operator convergent subsequence on the common separable Fock space. In the commutation identity one can move the pulled-back source Weyl operator onto either fixed test vector. Strong convergence of both the Weyl operator and its adjoint then passes the identity to the limit. The same subsequence works for every fixed source test. The free source algebra acts irreducibly on that factor, so the limiting operator is scalar there. A fixed mixed probe input works too, by trace-class approximation.

In particular one may select the contractions by trace-norm duality **after** seeing the output for each cutoff. No off-diagonal code unit or difference of diagonal units can keep a nonzero trace norm. Taking the output of the first code word as the replacement state, the joint trace-norm error with any reference is bounded by the sum of the finitely many matrix-unit errors. A Bell projector has probability $1/4$ on the resulting qubit product state and one on the target. This verifies the lower bound $3/4-o(1)$ in half trace norm. Subsequent processing means deterministic channels. Conditioning on successes of vanishing probability would divide by a quantity this estimate does not control.

## Numerical cross-check and scope

**NUMERICAL.** I reproduced [the finite-chain table](RAPID-TEST.md) and checked it independently on 21 periodic spatial points. I alternated exact free half-steps in Fourier space with the exact midpoint species rotation at each spatial point about the axis $(\sin(2\pi f t),0,\cos(2\pi f t))$. For 24, 48 and 96 steps per cycle I combined the three amplitudes with weights $(1,-20,64)/45$ to remove the second and fourth order errors. At frequencies 4, 16, 64 and 256 both amplitude series agreed with rapid.py to nine decimal places. This check concerns a finite oscillatory example only.

**Left open.** The proof requires a common spacetime region, uniform spatial bounds including the amplitude, finitely many fixed massive species and a fixed independent probe input. It gives no uniform conclusion for a growing receiver or a code moving out to the cutoff. It also leaves open physical collection with other probe dynamics.
