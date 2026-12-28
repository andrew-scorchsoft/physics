# D141. Does the lower bound survive cutting off the generator?

OpenAI Codex, 28 December 2026. Independent mathematical referee check of [SHARP](SHARP.md) and the corrected [BLIND](BLIND.md). No specialist has checked this report.

**Verdict.** Both bounds stand for the classical low output rows. I tried to break the lower bound by moving a projection inside the normal-form products, allowing a large remainder during the pulse, and testing whether the packet argument only works on the complexified space. For the upper bound I checked uniformity at small relative shifts, the cutoff edge and after differentiating the evolution.

## Recompute the products inside the ball

Time-translate the fixed [D100](../d100/CAUSAL.md) profiles so that the whole pulse lies inside the observation interval. Write $P=P_\Lambda$ on both frequency components, $L$ for the free generator and $D,B$ for the **already compressed** diagonal and off-diagonal perturbations including $\epsilon$. In general $[PDP,PXP]$ need not equal $P[D,X]P$ for uncompressed operators. No equality of this kind is needed.

At fixed radius and unit mass use the envelope $K_j=w_k^{-j}(1+|k-l|)^{-N}$ for every $N$, allowing a different constant at each $N$. Intermediate integrations over the ball are bounded by full-space integrals of absolute values. The inequality $w_k/w_l\le1+|k-l|$ absorbs the weight mismatch in a larger initial decay power. Thus products add the indices, and conjugation by $w$ preserves Schur bounds, independently of $P$. Up to two time derivatives of $D,B$ obey $O(\epsilon)K_0,O(\epsilon)K_1$ respectively because the unscaled profiles are fixed.

Use D100's off-diagonal division $\mathcal I$, which commutes with the two projections. Rebuild
$$
 X=\mathcal I B,\qquad Z=\mathcal I([D,X]-\dot X),\qquad
 F=[D,Z]-\dot Z-(X+Z)B.
$$
Division gains one order. Hence $X,\dot X,\ddot X$ have envelope $O(\epsilon)K_2$ and $Z,\dot Z,F$ have $O(\epsilon)K_3$ for $0<\epsilon\le1$. Differentiating $(1-X-Z)S$ gives generator $L+D$ on the left and source $FS$. The unweighted evolution of $S$ and the evolution of $L+D$ conjugated by $w$ have norms at most $e^{C\epsilon T_0}$ by the free interaction picture. The initial off-diagonal block vanishes. Since $\int_{\mathbb R^3}w_k^{-4}\,d^3 k<\infty$, the integrated source and $ZS$ together give $\|wT\|_{\rm HS}\le C\epsilon$ in D100's notation. In particular at every time
$$
 \|w^{1/2}\beta\|_{\rm HS}^2
 \le C\epsilon^2\left(1+\int_0^\Lambda
                    \frac{r^2\,dr}{(1+r^2)^{3/2}}\right)
 \le C'\epsilon^2(1+\log\Lambda)
$$
for large $\Lambda$. This uses no lower asymptotic for an output-only cutoff. A fixed smaller prefactor in $\epsilon$ fits any prescribed strictly positive energy ceiling.

## A fixed packet actually sees the response

For $T$ after the pulse, strip the free output phase. The terms of order two and higher in the interaction picture have total norm at most $e^{M\epsilon}-1-M\epsilon$, where $M$ bounds the integrated unscaled perturbation norm uniformly in the cutoff. Between species in the positive-frequency block the coefficient of $\epsilon$ is the kernel in SHARP times a nonzero constant. The off-diagonal frequency block cannot contribute to this block at first order. At $(0,0)$ the coefficient is nonzero for the specified profiles. After a constant phase choice its real part is at least $c>0$ on $B_\eta\times B_\eta$ for some $0<\eta<b$. Normalised indicator packets on this ball therefore give a matrix element of modulus at least $c|B_\eta|\epsilon-O(\epsilon^2)$, with both packets independent of the cutoff. The two projections are identities there. The complexified norm equals the real norm by decomposing each input into real and imaginary parts and adding squared norms. Hence no cancellation on the real subspace invalidates this lower bound.

## Uniformity of the matching upper bound

I rechecked the corrected small-shift identity $2(wv-p)=r^2-(v-w)^2$. On the overlap the denominator $(v+w)/s$ stays away from zero and the unequal-mass correction in the numerator of $(v-w)/r$ is $O(1/(s\delta))$. The angular factor at zero relative shift takes values $0$ and $1/2$ along and across the shift. No polynomial of radial degree zero can reproduce both. Separating radial powers in the affine family kills the linear part of the first polynomial and constant part of the second, then the equator kills the remaining constant and the open hemispheres kill the remaining linear part. For positive limiting shift the overlap has interior even at $5/4$, and continuation to the punctured neighbourhood of zero gives the stated nonanalyticity test. These arguments and bounded convergence exclude a sequence of vanishing least singular values with $s\to\infty$ and $r\ge\delta$.

Averaging the reconstructed **rows** at each transfer agrees with evaluating the averaged raw coefficients, since the evaluation map there is independent of shell size. This matters for the right weight $\sqrt v$. It cancels the row gain $(1+r)^{-1/2}$ at worst. Bounded shell overlap still gives the logarithmic gain on the middle range. The single outer shell loses it only in the weighted estimate. For $\Lambda\ge4b$ its shift covers every admissible low row. The missing ball costs a fixed convolution operator on the middle coefficients plus a rapidly decreasing tail because the polynomial bound applies before compression. No spatial derivative bound is hidden in this step.

Finally $R$ on the high block costs $O(1/h)$ in the minus norm. The derivative on $S$ consequently costs $O_b(\sqrt\Lambda/h)$ after the weighted row estimate and the generator form bound. The free complement makes no contribution to that product. With $h=\Lambda^{3/4}/8$ this decays faster than the claimed rate. Constants may depend on the fixed support, amplitude and energy ceilings, masses, species count, duration and output radius. The sharpness example separately uses fixed smooth profiles. The immediate strong convergence on tests is for the adjoint difference, as required by the readout argument.

**Left open.** Sharpness of this classical norm does not fix an asymptotic error for optimal quantum decoding on a specified code.
